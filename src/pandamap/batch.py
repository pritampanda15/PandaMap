"""
Batch analysis: run PandaMap over many structures (a folder of complexes or
docking poses) and collect the results in two tables.

    batch_summary.csv        one row per structure
    batch_interactions.csv   one row per contact, with a ``structure`` column
"""
import csv
import logging
import os

logger = logging.getLogger("pandamap")

STRUCTURE_EXTENSIONS = ('.pdb', '.cif', '.mmcif', '.pdbqt', '.ent')
DOCKING_LIGAND_EXTENSIONS = ('.pdbqt', '.pdb', '.cif', '.mmcif', '.ent', '.sdf', '.mol', '.mol2')


def expand_structure_paths(paths, extensions=STRUCTURE_EXTENSIONS):
    """Files as given; folders expanded to the structure files they contain."""
    files = []
    for path in paths:
        if os.path.isdir(path):
            files += sorted(os.path.join(path, name) for name in os.listdir(path)
                            if name.lower().endswith(extensions))
        else:
            files.append(path)
    return files


def analyze_batch(paths, output_dir='pandamap_batch', ligand_resname=None,
                  diagrams=('modern',), report=False, plots=False, json_export=False,
                  dpi=150, color_scheme=None, confidence=None, protein_file=None,
                  all_poses=False, ligand_pose=1, campaign_plot=True, **mapper_options):
    """
    Analyse several structures (or many separate docked ligands/poses against a
    shared ``protein_file``) and write combined tables.

    Parameters
    ----------
    paths : list of str
        Complex structure files/folders, OR standalone ligand files/folders
        (``.pdbqt``, ``.sdf``, ``.mol2``, ``.pdb``, ``.cif``) when
        ``protein_file`` is supplied.
    protein_file : str, optional
        Shared receptor file (PDB, mmCIF, or PDBQT) for docking campaign batch
        screening. Each item in ``paths`` is merged against this receptor.
    all_poses : bool, optional
        When ``protein_file`` is given, expand multi-pose ligand files
        (``.pdbqt``, ``.sdf``, ``.mol2``, multi-MODEL ``.pdb``) so every pose
        is screened as its own entry in ``batch_summary.csv``.
    """
    from .core import HybridProtLigMapper
    from .structure_io import parse_ligand_poses

    exts = DOCKING_LIGAND_EXTENSIONS if protein_file else STRUCTURE_EXTENSIONS
    files = expand_structure_paths(paths, extensions=exts)
    if not files:
        raise ValueError("No structure files found in: " + ", ".join(map(str, paths)))
    os.makedirs(output_dir, exist_ok=True)

    # Expand jobs into (label, structure_path, ligand_file_or_None, pose_idx)
    jobs = []
    for path in files:
        stem = os.path.splitext(os.path.basename(path))[0]
        if protein_file and all_poses:
            try:
                poses = parse_ligand_poses(path)
                n_p = len(poses)
            except Exception:
                n_p = 1
            if n_p > 1:
                for pidx in range(1, n_p + 1):
                    jobs.append((f"{stem}_pose{pidx}", protein_file, path, pidx))
            else:
                jobs.append((stem, protein_file, path, 1))
        elif protein_file:
            jobs.append((stem, protein_file, path, int(ligand_pose)))
        else:
            jobs.append((stem, path, None, 1))

    results, contact_rows, all_types = [], [], []
    campaign_records = []
    has_dock_scores = False
    seen = {}
    for number, (base_label, struct_path, lig_path, pose_idx) in enumerate(jobs, 1):
        seen[base_label] = seen.get(base_label, 0) + 1
        name = base_label if seen[base_label] == 1 else f"{base_label}_{seen[base_label]}"
        src_path = lig_path or struct_path
        row = {'structure': name, 'file': src_path, 'status': 'ok', 'error': ''}
        if protein_file:
            row['pose'] = pose_idx
        logger.info("[%d/%d] %s%s", number, len(jobs), src_path,
                    f" (pose {pose_idx})" if protein_file and all_poses else "")
        try:
            mapper = HybridProtLigMapper(
                struct_path,
                ligand_resname=ligand_resname,
                ligand_file=lig_path,
                ligand_pose=pose_idx,
                **mapper_options,
            )
            folder = os.path.join(output_dir, name)
            wants_files = bool(diagrams) or report or plots or json_export
            if wants_files:
                os.makedirs(folder, exist_ok=True)
            base = os.path.join(folder, f"{name}_interactions")
            mapper.run_analysis(output_file=base + ".png", diagrams=tuple(diagrams or ()),
                                generate_report=report, report_file=base + "_report.txt",
                                dpi=dpi, color_scheme=color_scheme, confidence=confidence)
            if plots:
                mapper.generate_interaction_plots(base + "_report.png", dpi=dpi)
            if json_export:
                mapper.export_interactions_json(base + ".json", include_score=True)

            data = mapper.interactions_as_dict()
            score = mapper.interaction_score()
            row.update({
                'ligand': data['ligand']['name'], 'ligand_chain': data['ligand']['chain'],
                'ligand_resnum': data['ligand']['number'],
                'n_interactions': data['summary']['n_interactions'],
                'n_residues': data['summary']['n_residues'],
                'interaction_score': score['score'],
            })
            if mapper.docking_score is not None:
                row['docking_score'] = mapper.docking_score
                has_dock_scores = True
            for itype, count in data['summary']['by_type'].items():
                row[itype] = count
                if itype not in all_types:
                    all_types.append(itype)
            for c in data['interactions']:
                contact_rows.append({
                    'structure': name, 'ligand': data['ligand']['name'],
                    'interaction_type': c['type'],
                    'protein_residue': c['residue']['name'],
                    'protein_resnum': c['residue']['number'],
                    'protein_chain': c['residue']['chain'],
                    'protein_atom': c['protein_atom'], 'ligand_atom': c['ligand_atom'],
                    'distance_A': round(c['distance'], 2),
                    'solvent_accessible': c['solvent_accessible'],
                    'note': c.get('note', ''),
                })
            if campaign_plot:
                from .diagram import _PRIORITY
                from .energy_attribution import attribute_energies
                from .figure_parts import residue_label
                try:
                    de_val = float(attribute_energies(mapper)['totals']['total'])
                except Exception:
                    de_val = float(score['score'])
                rmap = {}
                for itype, items in (mapper.interactions or {}).items():
                    for c_hit in items:
                        res_obj = c_hit.get('protein_residue')
                        if res_obj is None:
                            continue
                        rlbl = residue_label(res_obj, False)
                        dist_v = float(c_hit.get('distance', 3.5))
                        if rlbl not in rmap or _PRIORITY.get(itype, 99) < _PRIORITY.get(rmap[rlbl][0], 99):
                            rmap[rlbl] = (itype, dist_v)
                campaign_records.append({
                    'name': name,
                    'docking_score': float(mapper.docking_score) if mapper.docking_score is not None else None,
                    'de': de_val,
                    'interaction_score': float(score['score']),
                    'rmap': rmap,
                })
        except Exception as exc:
            row.update({'status': 'failed', 'error': str(exc)})
            logger.warning("  failed: %s", exc)
        results.append(row)

    summary_csv = os.path.join(output_dir, 'batch_summary.csv')
    fields = ['structure', 'file', 'status']
    if protein_file:
        fields.append('pose')
    fields += ['ligand', 'ligand_chain', 'ligand_resnum',
               'n_interactions', 'n_residues', 'interaction_score']
    if has_dock_scores:
        fields.append('docking_score')
    fields += sorted(all_types) + ['error']
    with open(summary_csv, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, restval='')
        writer.writeheader()
        for row in results:
            # a structure without a given contact type has zero of them
            writer.writerow({**{t: 0 for t in all_types if row['status'] == 'ok'}, **row})

    interactions_csv = os.path.join(output_dir, 'batch_interactions.csv')
    with open(interactions_csv, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=[
            'structure', 'ligand', 'interaction_type', 'protein_residue', 'protein_resnum',
            'protein_chain', 'protein_atom', 'ligand_atom', 'distance_A',
            'solvent_accessible', 'note'])
        writer.writeheader()
        writer.writerows(contact_rows)

    campaign_sar_png = None
    if campaign_plot and len(campaign_records) >= 2:
        try:
            from .campaign_sar import draw_campaign_sar
            from .colorschemes import load_color_scheme
            campaign_sar_png = draw_campaign_sar(
                campaign_records,
                output_file=os.path.join(output_dir, 'campaign_sar_landscape.png'),
                dpi=max(150, min(dpi, 300)),
                theme=load_color_scheme(color_scheme),
            )
        except Exception as exc:
            logger.warning("Could not draw campaign SAR landscape: %s", exc)

    failed = sum(1 for r in results if r['status'] != 'ok')
    logger.info("Batch complete: %d structure%s analysed, %d failed.",
                len(results) - failed, '' if len(results) - failed == 1 else 's', failed)
    logger.info("Summary: %s", summary_csv)
    logger.info("All contacts: %s", interactions_csv)
    return {'results': results, 'summary_csv': summary_csv,
            'interactions_csv': interactions_csv,
            'campaign_sar_png': campaign_sar_png}
