"""
OpenMM trajectory and live-simulation integration for PandaMap.

Zero required OpenMM dependency: ``openmm`` is never imported unless you pass
an OpenMM ``Topology`` / ``Simulation`` object or attach ``PandaMapReporter``
to a running OpenMM simulation.

Capabilities:
* **Pure-Rust OpenMM ``.dcd`` trajectories**: ``analyze_openmm_trajectory()``
  routes OpenMM ``DCDReporter`` (``.dcd``), OpenMM 8.1+ ``XTCReporter``
  (``.xtc``), multi-MODEL ``PDBReporter`` (``.pdb``), and optional ``HDF5Reporter``
  (``.h5`` via ``h5py``/``mdtraj``) directly into PandaMap's Rust spatial-hash
  engine for full occupancy maps, timelines, animated chord diagrams, snapshots,
  and 2D contact movies.
* **Live OpenMM ``PandaMapReporter``**: Drop directly into
  ``simulation.reporters.append(PandaMapReporter(...))`` to stream frames into
  a compact binary ``.dcd`` file with O(1) RAM and automatically run full
  PandaMap interaction analysis on ``finalize()``.
* **In-memory ``from_openmm(topology, positions)``**: Construct a
  ``HybridProtLigMapper`` straight from an OpenMM ``Simulation`` or
  ``(Topology, positions)`` pair.
* **Pure-Python OpenMM CHARMM-24 ``DcdWriter``**: Zero-dependency binary DCD
  writer used by ``PandaMapReporter`` and HDF5 conversion.
"""
import logging
import os
import struct
import tempfile

import numpy as np

logger = logging.getLogger("pandamap")

_AKMA_TO_PS = 0.04888821290839616

_STANDARD_POLYMER_RESNAMES = frozenset({
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HID', 'HIE',
    'HIP', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR',
    'VAL', 'ASH', 'GLH', 'CYX', 'CYM', 'LYN', 'MSE', 'ACE', 'NME', 'NHE',
    'DA', 'DT', 'DG', 'DC', 'A', 'U', 'G', 'C', 'ADE', 'THY', 'GUA', 'CYT', 'URA',
})
_TWO_LETTER_ELEMENTS = frozenset({
    'CL', 'BR', 'FE', 'ZN', 'MG', 'MN', 'CA', 'CU', 'CO', 'NI', 'NA', 'LI',
    'SE', 'SI', 'AS', 'AL', 'CD', 'HG', 'PT', 'PD', 'AU', 'AG', 'SR', 'BA',
})
_WATER_RESNAMES = frozenset({'HOH', 'WAT', 'H2O', 'TIP3', 'TP3', 'SOL', 'DOD', 'OPC'})


# ---------------------------------------------------------------------------
# Pure-Python OpenMM-Spec Binary CHARMM-24 DCD Writer (Zero Dependencies)
# ---------------------------------------------------------------------------

class DcdWriter:
    """
    Minimal streaming writer for OpenMM / CHARMM-24 little-endian ``.dcd`` files.
    Coordinates are written in Angstroms (``float32``) with optional 48-byte
    unit-cell records per frame, readable by PandaMap's Rust engine, VMD,
    MDTraj, and MDAnalysis.
    """

    def __init__(
        self,
        path,
        natoms,
        dt_ps=1.0,
        box_lengths_a=(80.0, 80.0, 80.0),
        has_unit_cell=True,
        first_step=0,
        interval=1,
        step_ps=None,
    ):
        self.path = path
        self.natoms = int(natoms)
        self.dt_ps = float(dt_ps)
        self.default_box = tuple(float(x) for x in box_lengths_a)
        self.has_unit_cell = bool(has_unit_cell)
        self.first_step = int(first_step)
        self.interval = max(1, int(interval))
        self.step_ps = float(step_ps) if step_ps is not None else None
        self.n_frames = 0
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self._fh = open(path, 'wb')
        self._write_header(n_frames=0)

    def _effective_delta_akma(self):
        if self.step_ps is not None and self.step_ps > 0:
            return float(self.step_ps / _AKMA_TO_PS)
        if self.dt_ps > 0:
            return float((self.dt_ps / self.interval) / _AKMA_TO_PS)
        return 0.0

    def _write_header(self, n_frames):
        hdr = bytearray(84)
        hdr[0:4] = b'CORD'
        struct.pack_into('<i', hdr, 4, int(n_frames))
        struct.pack_into('<i', hdr, 8, int(self.first_step))
        struct.pack_into('<i', hdr, 12, int(self.interval))
        struct.pack_into('<i', hdr, 16, int(self.first_step + max(0, n_frames - 1) * self.interval))
        struct.pack_into('<f', hdr, 40, self._effective_delta_akma())
        struct.pack_into('<i', hdr, 44, 1 if self.has_unit_cell else 0)
        struct.pack_into('<i', hdr, 80, 24)                # CHARMM 24 (OpenMM standard)

        self._fh.write(struct.pack('<i', 84))
        self._fh.write(hdr)
        self._fh.write(struct.pack('<i', 84))

        # Record 2: title
        title = b'Created by OpenMM / PandaMap'.ljust(80, b' ')
        self._fh.write(struct.pack('<ii', 84, 1))
        self._fh.write(title)
        self._fh.write(struct.pack('<i', 84))

        # Record 3: atom count
        self._fh.write(struct.pack('<iii', 4, self.natoms, 4))

    def write_frame(self, coords_angstrom, box_lengths_a=None):
        """Append one coordinate frame ``(natoms, 3)`` in Angstroms."""
        arr = np.asarray(coords_angstrom, dtype='<f4')
        if arr.shape != (self.natoms, 3):
            raise ValueError(f"Expected coords shape ({self.natoms}, 3), got {arr.shape}")
        if self.has_unit_cell:
            bx = self.default_box if box_lengths_a is None else tuple(float(x) for x in box_lengths_a)
            # OpenMM CHARMM-24 unit cell block: (a, gamma, b, beta, alpha, c)
            uc = struct.pack('<iddddddi', 48, bx[0], 90.0, bx[1], 90.0, 90.0, bx[2], 48)
            self._fh.write(uc)
        nbytes = self.natoms * 4
        hdr_b = struct.pack('<i', nbytes)
        for axis in range(3):
            self._fh.write(hdr_b)
            self._fh.write(np.ascontiguousarray(arr[:, axis], dtype='<f4').tobytes())
            self._fh.write(hdr_b)
        self.n_frames += 1

    def close(self):
        if self._fh and not self._fh.closed:
            # Patch authoritative n_frames, nstep, and delta (AKMA) in header
            nstep = int(self.first_step + max(0, self.n_frames - 1) * self.interval)
            self._fh.seek(8)
            self._fh.write(struct.pack('<i', self.n_frames))
            self._fh.seek(20)
            self._fh.write(struct.pack('<i', nstep))
            self._fh.seek(44)
            self._fh.write(struct.pack('<f', self._effective_delta_akma()))
            self._fh.flush()
            self._fh.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()


# ---------------------------------------------------------------------------
# OpenMM Position & Topology Extraction Helpers (Duck-Typed, Zero Hard Dep)
# ---------------------------------------------------------------------------

def _positions_to_angstrom(positions, units='nm'):
    """
    Convert OpenMM ``Quantity`` (nm or A), list of ``Vec3``, or NumPy array
    into an ``(N, 3)`` float64 NumPy array in Angstroms.
    """
    # OpenMM Quantity check without importing openmm
    if hasattr(positions, 'value_in_unit_system') or (hasattr(positions, 'unit') and hasattr(positions, '_value')):
        unit_str = str(getattr(positions, 'unit', '')).lower()
        raw = getattr(positions, '_value', positions)
        if hasattr(raw, '__iter__') and not isinstance(raw, np.ndarray):
            arr = np.array([[float(v.x), float(v.y), float(v.z)] if hasattr(v, 'x') else [float(v[0]), float(v[1]), float(v[2])] for v in raw], dtype=float)
        else:
            arr = np.asarray(raw, dtype=float)
        if 'angstrom' in unit_str:
            return arr
        # OpenMM default internal length unit is nanometer -> multiply by 10
        return arr * 10.0

    # Plain list of Vec3 or array
    if hasattr(positions, '__len__') and len(positions) > 0 and hasattr(positions[0], 'x'):
        arr = np.array([[float(v.x), float(v.y), float(v.z)] for v in positions], dtype=float)
    else:
        arr = np.asarray(positions, dtype=float)
    return arr * 10.0 if units == 'nm' else arr


def _time_to_ps(t_obj):
    """Convert an OpenMM time Quantity (fs, ps, ns, us, s) or float to picoseconds."""
    if t_obj is None:
        return None
    if hasattr(t_obj, 'unit') and hasattr(t_obj, '_value'):
        val = float(t_obj._value)
        ustr = str(t_obj.unit).lower()
        if 'femto' in ustr:
            return val * 1e-3
        if 'nano' in ustr:
            return val * 1e3
        if 'micro' in ustr:
            return val * 1e6
        if 'pico' in ustr:
            return val
        if 'second' in ustr:
            return val * 1e12
        return val
    return float(t_obj)


def _extract_box_lengths_angstrom(box_vectors):
    """Extract orthorhombic box lengths (a, b, c) in Angstroms from OpenMM periodic box vectors."""
    if box_vectors is None:
        return (80.0, 80.0, 80.0)
    try:
        arr = _positions_to_angstrom(box_vectors, units='nm')
        if arr.shape == (3, 3):
            return tuple(float(np.linalg.norm(arr[i])) for i in range(3))
        if arr.shape == (3,):
            return tuple(float(x) for x in arr)
    except Exception:
        pass
    return (80.0, 80.0, 80.0)


def write_openmm_topology_pdb(topology, positions, output_pdb, units='nm'):
    """
    Write an OpenMM ``Topology`` + ``positions`` pair cleanly to a PDB file
    using proper ``ATOM`` (protein) vs. ``HETATM`` (ligand/water/ion) records
    and element symbols, without requiring ``openmm.app.PDBFile`` to be present.
    """
    coords = _positions_to_angstrom(positions, units=units)
    os.makedirs(os.path.dirname(os.path.abspath(output_pdb)), exist_ok=True)
    serial = 0
    with open(output_pdb, 'w', encoding='utf-8') as fh:
        for chain_idx, chain in enumerate(topology.chains()):
            cid = (getattr(chain, 'id', '') or 'A').strip()[:1] or chr(65 + (chain_idx % 26))
            for res in chain.residues():
                rname = (getattr(res, 'name', 'UNK') or 'UNK').strip().upper()[:3]
                try:
                    rnum = int(getattr(res, 'id', 1))
                except (TypeError, ValueError):
                    rnum = int(getattr(res, 'index', 0)) + 1
                is_het = (rname not in _STANDARD_POLYMER_RESNAMES)
                rec = 'HETATM' if is_het else 'ATOM  '
                for atom in res.atoms():
                    serial += 1
                    idx = getattr(atom, 'index', serial - 1)
                    x, y, z = coords[idx]
                    aname = (getattr(atom, 'name', 'C') or 'C').strip()[:4]
                    el_obj = getattr(atom, 'element', None)
                    sym = getattr(el_obj, 'symbol', None) or (str(el_obj) if el_obj else '')
                    if sym:
                        elem = sym.strip().upper()[:2]
                    else:
                        alpha = ''.join(c for c in aname if c.isalpha()).upper()
                        elem = alpha[:2] if len(alpha) >= 2 and alpha[:2] in _TWO_LETTER_ELEMENTS else (alpha[:1] or 'C')
                    aname_fmt = f" {aname:<3}" if len(aname) < 4 and len(elem) == 1 else f"{aname:<4}"
                    fh.write(
                        f"{rec}{serial % 100000:5d} {aname_fmt} {rname:>3} {cid:1s}{rnum % 10000:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2}\n"
                    )
        fh.write("END\n")
    return output_pdb


def from_openmm(
    topology_or_simulation,
    positions=None,
    ligand_resname=None,
    ligand_chain=None,
    ligand_resnum=None,
    units='nm',
    detect=True,
    name='openmm_state.pdb',
    **mapper_kwargs,
):
    """
    Create a ``HybridProtLigMapper`` directly from an OpenMM ``Simulation`` or
    an ``(openmm.app.Topology, positions)`` pair.

    Parameters
    ----------
    topology_or_simulation : openmm.app.Simulation or openmm.app.Topology
        Active OpenMM ``Simulation`` (positions are read automatically via
        ``context.getState(getPositions=True)``) or an OpenMM ``Topology``.
    positions : Quantity or ndarray, optional
        Atomic positions (in nm by default, or OpenMM ``Quantity`` with any
        length unit). Required when passing a ``Topology`` instead of a
        ``Simulation``.
    detect : bool
        If True (default), immediately runs ``mapper.detect_interactions()``.
    name : str
        Logical display name assigned to ``mapper.structure_file`` for titles
        and reports (default: ``'openmm_state.pdb'``).
    """
    from .core import HybridProtLigMapper

    if hasattr(topology_or_simulation, 'topology') and hasattr(topology_or_simulation, 'context'):
        topology = topology_or_simulation.topology
        if positions is None:
            state = topology_or_simulation.context.getState(getPositions=True)
            positions = state.getPositions()
    else:
        topology = topology_or_simulation
        if positions is None:
            raise ValueError("positions must be provided when passing an OpenMM Topology.")

    tmp = tempfile.NamedTemporaryFile(suffix='_openmm.pdb', delete=False)
    tmp_path = tmp.name
    tmp.close()
    write_openmm_topology_pdb(topology, positions, tmp_path, units=units)
    try:
        mapper = HybridProtLigMapper(
            tmp_path,
            ligand_resname=ligand_resname,
            ligand_chain=ligand_chain,
            ligand_resnum=ligand_resnum,
            **mapper_kwargs,
        )
        mapper.structure_file = name
        if detect:
            mapper.detect_interactions()
        return mapper
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


def _convert_h5_to_dcd(h5_path, out_dcd, dt_ps=0.0):
    """Convert an MDTraj / OpenMM HDF5Reporter ``.h5`` file to ``.dcd`` using ``h5py``."""
    try:
        import h5py
    except ImportError as exc:
        raise ImportError(
            "Reading OpenMM/MDTraj .h5 trajectories requires 'h5py' (`pip install h5py`). "
            "Native OpenMM .dcd, .xtc, and multi-MODEL .pdb trajectories need no extra packages."
        ) from exc

    with h5py.File(h5_path, 'r') as h5:
        coords_nm = h5['coordinates'][:]          # shape (n_frames, n_atoms, 3) in nm
        n_frames, natoms, _ = coords_nm.shape
        if dt_ps <= 0.0 and 'time' in h5 and len(h5['time']) >= 2:
            dt_ps = float(h5['time'][1] - h5['time'][0])
        cell_lengths = h5['cell_lengths'][:] * 10.0 if 'cell_lengths' in h5 else None
        with DcdWriter(out_dcd, natoms=natoms, dt_ps=dt_ps) as dw:
            for i in range(n_frames):
                bx = tuple(cell_lengths[i]) if cell_lengths is not None else None
                dw.write_frame(coords_nm[i] * 10.0, box_lengths_a=bx)
    return out_dcd, dt_ps


def analyze_openmm_trajectory(
    topology_file,
    traj_file,
    output_dir='pandamap_openmm',
    positions=None,
    **kwargs,
):
    """
    Analyze an OpenMM MD trajectory (``.dcd``, ``.xtc``, multi-MODEL ``.pdb``,
    or ``.h5``) with PandaMap's pure-Rust spatial-hash engine and full 2D/3D
    visual pipeline (occupancy map, timeline, animated chord, snapshots, movies).

    ``topology_file`` may be a path (``.pdb``, ``.gro``, ``.prmtop``) OR an
    in-memory OpenMM ``Topology`` object (supply ``positions`` for initial
    coordinates if using an in-memory ``Topology``).
    """
    from .trajectory import analyze_md_trajectory

    os.makedirs(output_dir, exist_ok=True)
    cleanup = []
    topo_path = topology_file
    t_path = traj_file

    try:
        # Support passing an in-memory OpenMM Topology object directly
        if not isinstance(topology_file, str) and hasattr(topology_file, 'chains'):
            topo_path = os.path.join(output_dir, '_openmm_topology.pdb')
            if positions is None:
                n_atoms = sum(1 for _ in topology_file.atoms())
                positions = np.zeros((n_atoms, 3), dtype=float)
            write_openmm_topology_pdb(topology_file, positions, topo_path)
            cleanup.append(topo_path)

        # Optional HDF5 (.h5 / .hdf5) trajectory bridge -> binary DCD for Rust engine
        if t_path and os.path.splitext(t_path)[1].lower() in ('.h5', '.hdf5'):
            dcd_tmp = os.path.join(output_dir, '_openmm_converted.dcd')
            t_path, inferred_dt = _convert_h5_to_dcd(t_path, dcd_tmp, dt_ps=float(kwargs.get('dt_ps', 0.0)))
            if inferred_dt > 0.0 and not kwargs.get('dt_ps'):
                kwargs['dt_ps'] = inferred_dt
            cleanup.append(dcd_tmp)

        return analyze_md_trajectory(
            topology_file=topo_path,
            traj_file=t_path,
            output_dir=output_dir,
            **kwargs,
        )
    finally:
        for p in cleanup:
            try:
                os.unlink(p)
            except OSError:
                pass


# ---------------------------------------------------------------------------
# Live OpenMM Simulation Reporter (PandaMapReporter)
# ---------------------------------------------------------------------------

class PandaMapReporter:
    """
    Drop-in OpenMM ``Reporter`` that records protein-ligand trajectory frames
    to a compact binary ``.dcd`` file with O(1) memory during simulation and
    runs PandaMap's Rust interaction analysis on ``finalize()``.

    Example
    -------
    >>> from pandamap import PandaMapReporter
    >>> pm = PandaMapReporter("openmm_out", report_interval=5000, ligand_resname="LIG", every="1ns")
    >>> simulation.reporters.append(pm)
    >>> simulation.step(500_000)
    >>> result = pm.finalize()
    """

    def __init__(
        self,
        output_dir='pandamap_openmm',
        report_interval=1000,
        ligand_resname=None,
        ligand_chain=None,
        ligand_resnum=None,
        dt_ps=None,
        enforce_periodic_box=None,
        **analyze_kwargs,
    ):
        self.output_dir = output_dir
        self._reportInterval = int(report_interval)
        self.ligand_resname = ligand_resname
        self.ligand_chain = ligand_chain
        self.ligand_resnum = ligand_resnum
        self.dt_ps = dt_ps
        self._enforcePeriodicBox = enforce_periodic_box
        self.analyze_kwargs = dict(analyze_kwargs)

        self._topology_pdb = os.path.join(output_dir, 'openmm_topology.pdb')
        self._dcd_path = os.path.join(output_dir, 'openmm_trajectory.dcd')
        self._writer = None
        self._inferred_dt_ps = None
        self._prev_time_ps = None
        self.frames_recorded = 0

    def describeNextReport(self, simulation):
        """Standard OpenMM Reporter interface (compatible with OpenMM 7.x and 8.x)."""
        steps = self._reportInterval - (simulation.currentStep % self._reportInterval)
        # Return tuple: (steps, positions, velocities, forces, energies, enforcePeriodicBox)
        # Matching openmm.app.DCDReporter: None auto-wraps PBC systems and leaves
        # non-periodic vacuum/implicit-solvent systems unwrapped.
        return (steps, True, False, False, False, self._enforcePeriodicBox)

    def _simulation_has_pbc(self, simulation, box_vectors):
        if self._enforcePeriodicBox is not None:
            return bool(self._enforcePeriodicBox)
        if hasattr(simulation, 'system') and hasattr(simulation.system, 'usesPeriodicBoundaryConditions'):
            try:
                return bool(simulation.system.usesPeriodicBoundaryConditions())
            except Exception:
                pass
        if hasattr(simulation, 'topology') and hasattr(simulation.topology, 'getPeriodicBoxVectors'):
            try:
                return simulation.topology.getPeriodicBoxVectors() is not None
            except Exception:
                pass
        return box_vectors is not None

    def report(self, simulation, state):
        """Record one OpenMM state frame directly to binary DCD."""
        pos_a = _positions_to_angstrom(state.getPositions(), units='nm')
        raw_box = state.getPeriodicBoxVectors() if hasattr(state, 'getPeriodicBoxVectors') else None
        box_a = _extract_box_lengths_angstrom(raw_box)

        # Extract simulation time in picoseconds if available
        cur_time_ps = None
        if hasattr(state, 'getTime'):
            try:
                cur_time_ps = _time_to_ps(state.getTime())
            except Exception:
                cur_time_ps = None

        if self._writer is None:
            os.makedirs(self.output_dir, exist_ok=True)
            write_openmm_topology_pdb(simulation.topology, pos_a, self._topology_pdb, units='A')
            step_ps = None
            if hasattr(simulation, 'integrator') and hasattr(simulation.integrator, 'getStepSize'):
                try:
                    step_ps = _time_to_ps(simulation.integrator.getStepSize())
                except Exception:
                    step_ps = None

            dt = self.dt_ps
            if dt is None:
                dt = (step_ps * self._reportInterval) if step_ps else 1.0
            self._inferred_dt_ps = float(dt or 1.0)

            has_pbc = self._simulation_has_pbc(simulation, raw_box)
            first_step = int(getattr(simulation, 'currentStep', 0) or 0)
            if self.dt_ps is not None:
                # Explicit frame dt override: use nsavc=1 so header encodes dt_ps cleanly
                self._writer = DcdWriter(
                    self._dcd_path,
                    natoms=len(pos_a),
                    dt_ps=self._inferred_dt_ps,
                    box_lengths_a=box_a,
                    has_unit_cell=has_pbc,
                    first_step=0,
                    interval=1,
                )
            elif step_ps and step_ps > 0:
                # Exact OpenMM DCDFile header convention: istart=firstStep, nsavc=reportInterval, delta=step_ps
                self._writer = DcdWriter(
                    self._dcd_path,
                    natoms=len(pos_a),
                    dt_ps=self._inferred_dt_ps,
                    box_lengths_a=box_a,
                    has_unit_cell=has_pbc,
                    first_step=first_step,
                    interval=self._reportInterval,
                    step_ps=step_ps,
                )
            else:
                self._writer = DcdWriter(
                    self._dcd_path,
                    natoms=len(pos_a),
                    dt_ps=self._inferred_dt_ps,
                    box_lengths_a=box_a,
                    has_unit_cell=has_pbc,
                )
        elif cur_time_ps is not None and self._prev_time_ps is not None and self.dt_ps is None:
            delta_t = cur_time_ps - self._prev_time_ps
            if delta_t > 0:
                self._inferred_dt_ps = delta_t
                if self._writer.step_ps is None:
                    self._writer.dt_ps = delta_t

        self._prev_time_ps = cur_time_ps
        self._writer.write_frame(pos_a, box_lengths_a=box_a)
        self.frames_recorded += 1

    def finalize(self, **override_kwargs):
        """Close the DCD stream and run full PandaMap Rust trajectory analysis."""
        if self._writer is None or self.frames_recorded == 0:
            raise RuntimeError("PandaMapReporter recorded 0 frames before finalize().")
        self._writer.close()
        kw = dict(self.analyze_kwargs)
        kw.update(override_kwargs)
        # Let the Rust DCD decoder read exact (istart, nsavc, delta) from the
        # DCD header unless the caller explicitly overrode dt_ps.
        if 'dt_ps' not in kw and self.dt_ps is not None:
            kw['dt_ps'] = float(self.dt_ps)
        return analyze_openmm_trajectory(
            topology_file=self._topology_pdb,
            traj_file=self._dcd_path,
            output_dir=self.output_dir,
            ligand_resname=self.ligand_resname,
            ligand_chain=self.ligand_chain,
            ligand_resnum=self.ligand_resnum,
            **kw,
        )

    def __del__(self):
        try:
            if self._writer is not None:
                self._writer.close()
        except Exception:
            pass
