"""
AlphaFold 3 / Boltz-1 / Boltz-2 / Chai-1 / ColabFold confidence loader
(pLDDT, PAE, ipTM, pTM) for PandaMap 2D interaction diagrams and JSON exports.

Supported sources
-----------------
1. **Structure B-factor column** (``--plddt`` or automatic fallback):
   Reads per-atom pLDDT directly from any mmCIF/PDB produced by AlphaFold 3,
   Boltz, Chai-1, ColabFold, or ESMFold (auto-normalizes ``0–1`` scales to
   ``0–100``).
2. **AlphaFold 3** (``*_full_data_0.json`` + optional sibling
   ``*_summary_confidences_0.json``):
   Reads ``atom_plddts``, ``token_chain_ids``, ``token_res_ids``, ``pae``,
   ``iptm``, ``ptm``, and ``ranking_score``.
3. **Boltz-1 / Boltz-2** (``pae_*.npz``, ``plddt_*.npz``, ``confidence_*.json``,
   or the output directory containing them):
   Reads ``pae`` matrix, ``plddt``, ``iptm`` / ``ligand_iptm``, ``ptm``, and
   ``confidence_score``.
4. **Chai-1** (``scores.model_idx_*.npz``):
   Reads ``pae`` / ``predicted_aligned_error``, ``iptm``, ``ptm``, and
   ``aggregate_score``.
5. **Generic JSON / NPZ**:
   Accepts any JSON/NPZ containing ``pae`` or ``predicted_aligned_error``, plus
   optional ``plddt``, ``iptm``, ``ptm``.
"""
import glob
import json
import logging
import os
import re

import numpy as np

from .ligand2d import element_of

logger = logging.getLogger("pandamap")

# Standard AlphaFold pLDDT 4-band colour palette:
# (min_score, label, halo_colour, edge_colour, light_fill, dark_fill, light_text, dark_text)
PLDDT_BANDS = (
    (90.0, "pLDDT ≥90 (Very high)", "#0053D6", "#0053D6", "#DCEBFF", "#152847", "#003E9E", "#7CC0FF"),
    (70.0, "pLDDT 70–90 (Confident)", "#65CBF3", "#1F9BCF", "#E3F6FD", "#113344", "#0E6B94", "#65CBF3"),
    (50.0, "pLDDT 50–70 (Low)", "#FFDB13", "#C79200", "#FFF8D4", "#3D310D", "#8F6600", "#FFDB13"),
    (0.0,  "pLDDT <50 (Very low)", "#FF7D45", "#D9531E", "#FFE6DB", "#422014", "#B03A0E", "#FF9266"),
)


def plddt_style(score, dark=False):
    """Return styling dict for a 0–100 pLDDT score."""
    val = float(score)
    for threshold, label, halo, edge, lfill, dfill, ltxt, dtxt in PLDDT_BANDS:
        if val >= threshold:
            return {
                "label": label,
                "halo": halo,
                "edge": edge,
                "fill": dfill if dark else lfill,
                "text": dtxt if dark else ltxt,
            }
    _, label, halo, edge, lfill, dfill, ltxt, dtxt = PLDDT_BANDS[-1]
    return {
        "label": label,
        "halo": halo,
        "edge": edge,
        "fill": dfill if dark else lfill,
        "text": dtxt if dark else ltxt,
    }


def pae_colour(pae_a, dark=False):
    """Colour for interface PAE (Angstrom): <5 good, 5-10 moderate, >10 uncertain."""
    val = float(pae_a)
    if val < 5.0:
        return "#34D399" if dark else "#0F8A5F"
    if val <= 10.0:
        return "#FBBF24" if dark else "#B4690E"
    return "#FB7185" if dark else "#D9480F"


def _normalize_plddt_array(vals):
    """Normalize a pLDDT array to 0–100 scale if stored in 0–1."""
    arr = np.asarray(vals, dtype=float)
    if arr.size == 0:
        return arr
    finite = arr[np.isfinite(arr)]
    if finite.size and float(finite.max()) <= 1.05 and float(finite.min()) >= 0.0:
        return arr * 100.0
    return arr


def _extract_bfactor_plddt(mapper):
    """Read per-residue (protein) and per-atom (ligand) pLDDT from structure B-factors."""
    all_b = []
    for atom in mapper.model.get_atoms():
        if element_of(atom) != "H":
            all_b.append(float(atom.get_bfactor()))
    scale = 100.0 if (all_b and max(all_b) <= 1.05 and min(all_b) >= 0.0) else 1.0

    ligand_atom_plddt = {}
    for atom in mapper.ligand_atoms:
        if element_of(atom) != "H":
            val = float(atom.get_bfactor()) * scale
            ligand_atom_plddt[id(atom)] = float(np.clip(val, 0.0, 100.0))

    residue_plddt = {}
    for chain in mapper.model:
        for res in chain:
            if res.id[0] != " ":
                continue
            vals = [float(a.get_bfactor()) * scale for a in res if element_of(a) != "H"]
            if not vals:
                vals = [float(a.get_bfactor()) * scale for a in res]
            if vals:
                key = (res.resname.strip(), int(res.id[1]), chain.id)
                residue_plddt[key] = float(np.clip(np.mean(vals), 0.0, 100.0))

    return residue_plddt, ligand_atom_plddt


def _scalar_float(val):
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return float(val)
    arr = np.asarray(val)
    if arr.size == 1:
        return float(arr.reshape(-1)[0])
    return None


def _build_default_token_map(mapper):
    """
    Build standard AF3/Boltz/Chai token ordering from the structure model:
    - Each standard polymer residue (res.id[0] == ' ') -> 1 token
    - Each non-water HETATM heavy atom (ligand, cofactors, ions) -> 1 token per heavy atom
    Returns (prot_res_to_tokens, lig_atom_id_to_token, total_tokens).
    """
    prot_res_to_tokens = {}
    lig_atom_id_to_token = {}
    lig_ids = {id(a) for a in mapper.ligand_atoms}
    tok = 0
    for chain in mapper.model:
        for res in chain:
            het = res.id[0]
            rname = res.resname.strip().upper()
            if het == " ":
                key = (rname, int(res.id[1]), chain.id)
                prot_res_to_tokens[key] = [tok]
                tok += 1
            elif het != "W" and rname not in ("HOH", "WAT", "H2O", "DOD"):
                for atom in res:
                    if element_of(atom) == "H":
                        continue
                    if id(atom) in lig_ids:
                        lig_atom_id_to_token[id(atom)] = tok
                    tok += 1
    return prot_res_to_tokens, lig_atom_id_to_token, tok


def _map_af3_tokens(mapper, token_chain_ids, token_res_ids):
    """Map AF3 explicit (token_chain_ids, token_res_ids) onto protein residues & ligand atoms."""
    prot_res_to_tokens = {}
    lig_res = getattr(mapper, "ligand_residue", None)
    lig_chain = lig_res.get_parent().id if lig_res is not None else None
    lig_resnum = int(lig_res.id[1]) if lig_res is not None else None
    lig_heavy = [a for a in mapper.ligand_atoms if element_of(a) != "H"]

    # Map (chain, resnum) -> resname for protein residues
    prot_lookup = {}
    for chain in mapper.model:
        for res in chain:
            if res.id[0] == " ":
                prot_lookup[(chain.id, int(res.id[1]))] = (res.resname.strip(), int(res.id[1]), chain.id)

    lig_tokens = []
    for idx, (ch, rn) in enumerate(zip(token_chain_ids, token_res_ids)):
        ch_s = str(ch).strip()
        rn_i = int(rn)
        pkey = prot_lookup.get((ch_s, rn_i))
        if pkey is not None:
            prot_res_to_tokens.setdefault(pkey, []).append(idx)
        elif lig_chain is not None and ch_s == lig_chain and rn_i == lig_resnum:
            lig_tokens.append(idx)

    # Fallback: if ligand chain/resnum in CIF differs from AF3 token_res_ids (e.g. renumbered 1),
    # match the chain with token count equal to len(lig_heavy).
    if not lig_tokens and lig_heavy:
        by_chain = {}
        for idx, (ch, rn) in enumerate(zip(token_chain_ids, token_res_ids)):
            ch_s = str(ch).strip()
            if (ch_s, int(rn)) not in prot_lookup:
                by_chain.setdefault(ch_s, []).append(idx)
        if lig_chain in by_chain:
            lig_tokens = by_chain[lig_chain]
        else:
            for toks in by_chain.values():
                if len(toks) == len(lig_heavy):
                    lig_tokens = toks
                    break

    lig_atom_id_to_token = {}
    if lig_tokens and len(lig_tokens) == len(lig_heavy):
        for atom, tid in zip(lig_heavy, lig_tokens):
            lig_atom_id_to_token[id(atom)] = tid

    return prot_res_to_tokens, lig_atom_id_to_token, lig_tokens


def _compute_interface_pae(mapper, pae_mat, prot_res_to_tokens, lig_atom_id_to_token, lig_tokens):
    """
    Compute symmetric interface PAE (in Angstrom) for:
      - each protein residue interacting with the ligand: residue_pae[(resname, resnum, chain)]
      - each ligand heavy atom: ligand_atom_pae[id(atom)]
      - overall mean_interface_pae across contacting protein-ligand pairs
    """
    n_tok = pae_mat.shape[0]
    lig_toks_all = [t for t in (lig_tokens or list(lig_atom_id_to_token.values())) if 0 <= t < n_tok]
    if not lig_toks_all:
        return {}, {}, None

    # Gather which ligand atoms each residue contacts (if interactions already detected)
    res_to_lig_toks = {}
    for items in (getattr(mapper, "interactions", None) or {}).values():
        for hit in items:
            res = hit.get("protein_residue")
            latom = hit.get("ligand_atom")
            if res is None:
                continue
            rkey = (res.resname.strip(), int(res.id[1]), res.get_parent().id)
            ltok = lig_atom_id_to_token.get(id(latom)) if latom is not None else None
            if ltok is not None and 0 <= ltok < n_tok:
                res_to_lig_toks.setdefault(rkey, set()).add(ltok)
            else:
                res_to_lig_toks.setdefault(rkey, set())

    residue_pae = {}
    all_contact_paes = []
    pocket_prot_toks = set()

    for rkey, ptoks in prot_res_to_tokens.items():
        valid_p = [t for t in ptoks if 0 <= t < n_tok]
        if not valid_p:
            continue
        target_l = sorted(res_to_lig_toks.get(rkey) or lig_toks_all)
        sub_pl = pae_mat[np.ix_(valid_p, target_l)]
        sub_lp = pae_mat[np.ix_(target_l, valid_p)]
        val = float(0.5 * (np.mean(sub_pl) + np.mean(sub_lp)))
        residue_pae[rkey] = val
        if rkey in res_to_lig_toks:
            all_contact_paes.append(val)
            pocket_prot_toks.update(valid_p)

    ligand_atom_pae = {}
    if pocket_prot_toks:
        p_idx = sorted(pocket_prot_toks)
        for aid, ltok in lig_atom_id_to_token.items():
            if 0 <= ltok < n_tok:
                v = float(0.5 * (np.mean(pae_mat[p_idx, ltok]) + np.mean(pae_mat[ltok, p_idx])))
                ligand_atom_pae[aid] = v

    mean_iface = float(np.mean(all_contact_paes)) if all_contact_paes else None
    return residue_pae, ligand_atom_pae, mean_iface


def _discover_companion_files(path):
    """Given a confidence file or directory, collect related JSON/NPZ confidence files."""
    files = []
    if os.path.isdir(path):
        for pat in ("*full_data*.json", "*summary_confidences*.json", "*confidence*.json",
                    "*pae*.npz", "*plddt*.npz", "scores*.npz", "*.json", "*.npz"):
            files.extend(sorted(glob.glob(os.path.join(path, pat))))
    else:
        files.append(path)
        parent = os.path.dirname(os.path.abspath(path))
        base = os.path.basename(path)
        # AF3: full_data_0.json <-> summary_confidences_0.json
        if "full_data" in base:
            sib = os.path.join(parent, base.replace("full_data", "summary_confidences"))
            if os.path.isfile(sib):
                files.append(sib)
        elif "summary_confidences" in base:
            sib = os.path.join(parent, base.replace("summary_confidences", "full_data"))
            if os.path.isfile(sib):
                files.append(sib)
        # Boltz: confidence_<stem>.json <-> pae_<stem>.npz <-> plddt_<stem>.npz
        m = re.match(r"^(confidence|pae|plddt)_(.+)\.(json|npz)$", base)
        if m:
            stem = m.group(2)
            for prefix, ext in (("confidence", "json"), ("pae", "npz"), ("plddt", "npz")):
                cand = os.path.join(parent, f"{prefix}_{stem}.{ext}")
                if os.path.isfile(cand):
                    files.append(cand)
    # Deduplicate preserving order
    return list(dict.fromkeys(os.path.abspath(f) for f in files if os.path.isfile(f)))


def load_confidence_data(mapper, confidence_path=None):
    """
    Load pLDDT and (when available) PAE / ipTM / pTM confidence data for ``mapper``.

    Parameters
    ----------
    mapper : HybridProtLigMapper
        Structure mapper (ideally after ``detect_interactions()`` so interface
        PAE focuses on the actual contacting pocket residues).
    confidence_path : str or dict, optional
        - ``None``: read pLDDT from structure B-factors (works directly on AF3,
          Boltz, Chai-1, and ColabFold PDB/mmCIF files).
        - ``str``: path to an AF3 JSON, Boltz NPZ/JSON/dir, Chai-1 scores NPZ,
          or generic PAE JSON/NPZ file.
        - ``dict``: pre-built confidence dict (returned as-is).

    Returns
    -------
    dict
        Keys: ``source``, ``residue_plddt``, ``ligand_atom_plddt``,
        ``residue_pae``, ``ligand_atom_pae``, ``mean_ligand_plddt``,
        ``mean_pocket_plddt``, ``mean_interface_pae``, ``iptm``, ``ptm``,
        ``ranking_score``, ``has_pae``.
    """
    if isinstance(confidence_path, dict):
        return confidence_path

    residue_plddt, ligand_atom_plddt = _extract_bfactor_plddt(mapper)
    source = "B-factor pLDDT"
    pae_mat = None
    token_chain_ids = None
    token_res_ids = None
    atom_plddts = None
    plddt_1d = None
    iptm = None
    ptm = None
    ranking_score = None

    if confidence_path:
        if not os.path.exists(confidence_path):
            raise FileNotFoundError(f"Confidence file or directory not found: {confidence_path}")
        files = _discover_companion_files(confidence_path)
        for fpath in files:
            low = os.path.basename(fpath).lower()
            if fpath.endswith(".json"):
                with open(fpath, encoding="utf-8") as fh:
                    data = json.load(fh)
                if isinstance(data, list) and data and isinstance(data[0], dict):
                    data = data[0]
                if not isinstance(data, dict):
                    continue
                if "token_chain_ids" in data and "pae" in data:
                    source = "AlphaFold 3"
                    token_chain_ids = data.get("token_chain_ids")
                    token_res_ids = data.get("token_res_ids")
                    pae_mat = np.asarray(data["pae"], dtype=float)
                    if "atom_plddts" in data:
                        atom_plddts = _normalize_plddt_array(data["atom_plddts"])
                elif "pae" in data or "predicted_aligned_error" in data:
                    raw_pae = data.get("pae") if "pae" in data else data.get("predicted_aligned_error")
                    if raw_pae is not None:
                        pae_mat = np.asarray(raw_pae, dtype=float)
                        if source == "B-factor pLDDT":
                            source = "Predicted confidence"
                if "plddt" in data and plddt_1d is None:
                    plddt_1d = _normalize_plddt_array(data["plddt"])
                if "ligand_iptm" in data or "confidence_score" in data or "complex_plddt" in data:
                    if source == "B-factor pLDDT":
                        source = "Boltz"
                if "fraction_disordered" in data or "chain_pair_iptm" in data:
                    source = "AlphaFold 3"
                if iptm is None:
                    iptm = _scalar_float(data.get("ligand_iptm", data.get("iptm")))
                if ptm is None:
                    ptm = _scalar_float(data.get("ptm"))
                if ranking_score is None:
                    ranking_score = _scalar_float(
                        data.get("ranking_score", data.get("confidence_score", data.get("aggregate_score")))
                    )

            elif fpath.endswith(".npz"):
                with np.load(fpath, allow_pickle=False) as npz:
                    keys = set(npz.files)
                    if "aggregate_score" in keys or "per_chain_ptm" in keys or "scores.model_idx" in low:
                        source = "Chai-1"
                    elif source == "B-factor pLDDT":
                        source = "Boltz" if ("pae_" in low or "plddt_" in low) else "Predicted confidence"
                    if pae_mat is None:
                        for k in ("pae", "predicted_aligned_error"):
                            if k in keys:
                                arr = np.asarray(npz[k], dtype=float)
                                if arr.ndim == 3 and arr.shape[0] == 1:
                                    arr = arr[0]
                                if arr.ndim == 2:
                                    pae_mat = arr
                                    break
                    if plddt_1d is None and "plddt" in keys:
                        arr = _normalize_plddt_array(npz["plddt"])
                        if arr.ndim > 1:
                            arr = arr.reshape(-1)
                        plddt_1d = arr
                    if iptm is None and "iptm" in keys:
                        iptm = _scalar_float(npz["iptm"])
                    if ptm is None and "ptm" in keys:
                        ptm = _scalar_float(npz["ptm"])
                    if ranking_score is None and "aggregate_score" in keys:
                        ranking_score = _scalar_float(npz["aggregate_score"])

    # If AF3 atom_plddts matches all heavy atoms (or all atoms) in model order, apply it
    if atom_plddts is not None and atom_plddts.size > 0:
        all_atoms = list(mapper.model.get_atoms())
        heavy_atoms = [a for a in all_atoms if element_of(a) != "H"]
        matched_atoms = (
            all_atoms if len(all_atoms) == len(atom_plddts)
            else (heavy_atoms if len(heavy_atoms) == len(atom_plddts) else None)
        )
        if matched_atoms is not None:
            lig_ids = {id(a) for a in mapper.ligand_atoms}
            res_accum = {}
            for atom, score in zip(matched_atoms, atom_plddts):
                s = float(np.clip(score, 0.0, 100.0))
                if id(atom) in lig_ids and element_of(atom) != "H":
                    ligand_atom_plddt[id(atom)] = s
                res = atom.get_parent()
                if res.id[0] == " " and element_of(atom) != "H":
                    rkey = (res.resname.strip(), int(res.id[1]), res.get_parent().id)
                    res_accum.setdefault(rkey, []).append(s)
            for rkey, vals in res_accum.items():
                residue_plddt[rkey] = float(np.mean(vals))

    # Build token mapping for PAE (and Boltz/Chai 1D token pLDDT if provided)
    residue_pae = {}
    ligand_atom_pae = {}
    mean_interface_pae = None

    if token_chain_ids is not None and token_res_ids is not None:
        prot_tok_map, lig_atom_tok_map, lig_tokens = _map_af3_tokens(
            mapper, token_chain_ids, token_res_ids
        )
    else:
        prot_tok_map, lig_atom_tok_map, _ = _build_default_token_map(mapper)
        lig_tokens = list(lig_atom_tok_map.values())

    if plddt_1d is not None and plddt_1d.size > 0:
        n_p = len(plddt_1d)
        for rkey, toks in prot_tok_map.items():
            valid = [t for t in toks if 0 <= t < n_p]
            if valid:
                residue_plddt[rkey] = float(np.clip(np.mean(plddt_1d[valid]), 0.0, 100.0))
        for aid, tid in lig_atom_tok_map.items():
            if 0 <= tid < n_p:
                ligand_atom_plddt[aid] = float(np.clip(plddt_1d[tid], 0.0, 100.0))

    if pae_mat is not None and pae_mat.ndim == 2 and pae_mat.shape[0] == pae_mat.shape[1]:
        residue_pae, ligand_atom_pae, mean_interface_pae = _compute_interface_pae(
            mapper, pae_mat, prot_tok_map, lig_atom_tok_map, lig_tokens
        )

    # Summary means over ligand and contacting pocket residues
    lig_vals = list(ligand_atom_plddt.values())
    mean_ligand_plddt = float(np.mean(lig_vals)) if lig_vals else None

    contacting_rkeys = set()
    for items in (getattr(mapper, "interactions", None) or {}).values():
        for hit in items:
            res = hit.get("protein_residue")
            if res is not None:
                contacting_rkeys.add((res.resname.strip(), int(res.id[1]), res.get_parent().id))
    pocket_vals = [residue_plddt[k] for k in contacting_rkeys if k in residue_plddt]
    mean_pocket_plddt = float(np.mean(pocket_vals)) if pocket_vals else None

    return {
        "source": source,
        "residue_plddt": residue_plddt,
        "ligand_atom_plddt": ligand_atom_plddt,
        "residue_pae": residue_pae,
        "ligand_atom_pae": ligand_atom_pae,
        "mean_ligand_plddt": mean_ligand_plddt,
        "mean_pocket_plddt": mean_pocket_plddt,
        "mean_interface_pae": mean_interface_pae,
        "iptm": iptm,
        "ptm": ptm,
        "ranking_score": ranking_score,
        "has_pae": bool(residue_pae),
    }


def summarize_confidence_for_json(conf, contacting_keys=None):
    """Build a JSON-serializable summary block of confidence metrics."""
    if not conf:
        return None
    per_res = {}
    keys = contacting_keys if contacting_keys is not None else conf.get("residue_plddt", {}).keys()
    for rkey in sorted(keys, key=lambda k: (k[2], k[1], k[0])):
        rname, rnum, ch = rkey
        lbl = f"{rname}{rnum}:{ch}" if ch else f"{rname}{rnum}"
        entry = {}
        if rkey in conf.get("residue_plddt", {}):
            entry["plddt"] = round(float(conf["residue_plddt"][rkey]), 2)
        if rkey in conf.get("residue_pae", {}):
            entry["interface_pae_A"] = round(float(conf["residue_pae"][rkey]), 2)
        if entry:
            per_res[lbl] = entry
    return {
        "source": conf.get("source"),
        "mean_ligand_plddt": round(conf["mean_ligand_plddt"], 2) if conf.get("mean_ligand_plddt") is not None else None,
        "mean_pocket_plddt": round(conf["mean_pocket_plddt"], 2) if conf.get("mean_pocket_plddt") is not None else None,
        "mean_interface_pae_A": round(conf["mean_interface_pae"], 2) if conf.get("mean_interface_pae") is not None else None,
        "iptm": round(conf["iptm"], 4) if conf.get("iptm") is not None else None,
        "ptm": round(conf["ptm"], 4) if conf.get("ptm") is not None else None,
        "ranking_score": round(conf["ranking_score"], 4) if conf.get("ranking_score") is not None else None,
        "residues": per_res,
    }
