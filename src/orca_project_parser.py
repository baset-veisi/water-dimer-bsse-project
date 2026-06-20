"""
orca_project_parser.py

Small ORCA log parser for water-dimer BSSE project.

Designed for repeated ORCA calculations such as:
    01_monomer_opt.log
    02_dimer_opt.log
    03_cp_fragA.log
    04_cp_fragB.log
"""

from __future__ import annotations

from pathlib import Path
import math
import re
from typing import Dict, List, Optional, Tuple, Union

try:
    import pandas as pd
except Exception:
    pd = None


PARSER_VERSION = "2026-06-16-internal-coordinates-fixed"

HARTREE_TO_KCAL_MOL = 627.5094740631
HARTREE_TO_KJ_MOL = 2625.4996394799

PathLike = Union[str, Path]


def _read_text(path: PathLike) -> str:
    return Path(path).read_text(errors="ignore")


def _parse_input_lines(text: str) -> List[str]:
    """Return ORCA input lines from the echoed INPUT FILE block."""
    m = re.search(
        r"INPUT FILE\s*=+\s*NAME\s*=.*?\n(?P<body>.*?)(?:\*+END OF INPUT\*+)",
        text,
        re.S,
    )

    lines: List[str] = []
    if m:
        source = m.group("body").splitlines()
    else:
        source = text.splitlines()

    for raw in source:
        mm = re.match(r"\|\s*\d+>\s?(.*)", raw)
        if mm:
            lines.append(mm.group(1).rstrip())

    return lines


def _parse_keyword_lines(input_lines: List[str]) -> List[str]:
    return [line.strip() for line in input_lines if line.strip().startswith("!")]


def _infer_method_basis(keyword_lines: List[str]) -> Tuple[Optional[str], Optional[str]]:
    tokens: List[str] = []
    for line in keyword_lines:
        tokens.extend(line.replace("!", " ").split())

    known_methods = [
        "B3LYP/G", "B3LYP", "B3LYP-D3BJ", "B3LYP-D4",
        "PBE", "PBE0", "RI-MP2", "MP2",
        "r2SCAN-3c", "B97-3c", "wB97X-3c",
    ]
    known_basis = [
        "6-31G(d,p)", "6-31+G(d,p)", "6-31G(d)",
        "def2-SVP", "def2-TZVP", "def2-QZVP",
        "cc-pVDZ", "cc-pVTZ", "aug-cc-pVDZ", "aug-cc-pVTZ",
    ]

    method = next((t for t in tokens if t in known_methods), None)
    basis = next((t for t in tokens if t in known_basis), None)
    return method, basis


def _parse_final_energy(text: str) -> Optional[float]:
    values = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    return float(values[-1]) if values else None


def _parse_scf_energies(text: str) -> List[float]:
    return [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)]


def _parse_runtime_seconds(text: str) -> Optional[float]:
    m = re.search(
        r"TOTAL RUN TIME:\s*(\d+)\s*days\s*(\d+)\s*hours\s*(\d+)\s*minutes\s*(\d+)\s*seconds\s*(\d+)\s*msec",
        text,
    )
    if not m:
        return None
    days, hours, minutes, seconds, msec = map(int, m.groups())
    return days * 86400 + hours * 3600 + minutes * 60 + seconds + msec / 1000.0


def _parse_charge_mult(text: str) -> Tuple[Optional[int], Optional[int]]:
    for line in _parse_input_lines(text):
        m = re.match(r"\*\s+(xyz|int)\s+(-?\d+)\s+(\d+)", line.strip(), re.I)
        if m:
            return int(m.group(2)), int(m.group(3))
    return None, None


def _parse_natoms(text: str) -> Optional[int]:
    values = re.findall(r"Number of atoms\s+\.*\s+(\d+)", text)
    return int(values[-1]) if values else None


def _parse_basis_dimension(text: str) -> Optional[int]:
    values = re.findall(r"(?:Basis Dimension|Number of basis functions)\s+\.*\s+(\d+)", text)
    return int(values[-1]) if values else None


def _parse_basis_name(text: str) -> Optional[str]:
    m = re.search(r"Your calculation utilizes the basis:\s*([^\n]+)", text)
    return m.group(1).strip() if m else None


def _parse_auxj_basis_name(text: str) -> Optional[str]:
    m = re.search(r"Your calculation utilizes the auxiliary basis:\s*([^\n]+)", text)
    return m.group(1).strip() if m else None


def _parse_dipole_debye(text: str) -> Optional[Tuple[float, float, float]]:
    values = re.findall(
        r"x,y,z\s+\[Debye\]:\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)",
        text,
    )
    if not values:
        return None
    return tuple(float(v) for v in values[-1])


def _parse_all_cartesian_blocks(text: str) -> List[List[Dict[str, Union[str, float]]]]:
    pattern = re.compile(
        r"CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\s*\n"
        r"(?P<body>(?:\s*[A-Z][a-z]?:?\s+[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"
        r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"
        r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s*\n)+)",
        re.M,
    )

    blocks: List[List[Dict[str, Union[str, float]]]] = []
    for match in pattern.finditer(text):
        block = []
        for line in match.group("body").splitlines():
            parts = line.split()
            if len(parts) >= 4:
                block.append(
                    {
                        "element": parts[0].replace(":", ""),
                        "x": float(parts[1]),
                        "y": float(parts[2]),
                        "z": float(parts[3]),
                    }
                )
        if block:
            blocks.append(block)

    return blocks


def _parse_final_geometry(text: str) -> List[Dict[str, Union[str, float]]]:
    """
    Return final Cartesian geometry.

    For optimization jobs, this uses the last Cartesian block before
    'OPTIMIZATION RUN DONE'. Otherwise it uses the last Cartesian block.
    """
    opt_done = text.find("*** OPTIMIZATION RUN DONE ***")
    search_text = text[:opt_done] if opt_done != -1 else text

    blocks = _parse_all_cartesian_blocks(search_text)
    if blocks:
        return blocks[-1]

    blocks = _parse_all_cartesian_blocks(text)
    return blocks[-1] if blocks else []


def _parse_all_internal_blocks(text: str) -> List[List[Dict[str, Union[str, int, float]]]]:
    """
    Parse ORCA 'INTERNAL COORDINATES (ANGSTROEM)' blocks.

    Each row has:
        element, ref1, ref2, ref3, distance_A, angle_deg, dihedral_deg
    """
    pattern = re.compile(
        r"INTERNAL COORDINATES \(ANGSTROEM\)\s*\n-+\s*\n"
        r"(?P<body>(?:\s*[A-Z][a-z]?:?\s+\d+\s+\d+\s+\d+\s+"
        r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"
        r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s+"
        r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?\s*\n)+)",
        re.M,
    )

    blocks: List[List[Dict[str, Union[str, int, float]]]] = []

    for match in pattern.finditer(text):
        block: List[Dict[str, Union[str, int, float]]] = []
        for line in match.group("body").splitlines():
            parts = line.split()
            if len(parts) >= 7:
                block.append(
                    {
                        "element": parts[0].replace(":", ""),
                        "ref1": int(parts[1]),
                        "ref2": int(parts[2]),
                        "ref3": int(parts[3]),
                        "distance_A": float(parts[4]),
                        "angle_deg": float(parts[5]),
                        "dihedral_deg": float(parts[6]),
                    }
                )
        if block:
            blocks.append(block)

    return blocks


def _parse_final_internal_coordinates(text: str) -> List[Dict[str, Union[str, int, float]]]:
    """
    Return final ORCA-style internal-coordinate block.

    For optimization jobs, this uses the last internal-coordinate block before
    'OPTIMIZATION RUN DONE'. Otherwise it uses the last internal-coordinate block.
    """
    opt_done = text.find("*** OPTIMIZATION RUN DONE ***")
    search_text = text[:opt_done] if opt_done != -1 else text

    blocks = _parse_all_internal_blocks(search_text)
    if blocks:
        return blocks[-1]

    blocks = _parse_all_internal_blocks(text)
    return blocks[-1] if blocks else []


def internal_coordinates_to_zmatrix_text(
    internal_coordinates: List[Dict[str, Union[str, int, float]]],
    decimals: int = 10,
) -> str:
    """Convert parsed internal coordinates to compact ORCA-style Z-matrix text."""
    lines = []

    for row in internal_coordinates:
        lines.append(
            f"{str(row['element']):2s} "
            f"{int(row['ref1']):2d} {int(row['ref2']):2d} {int(row['ref3']):2d} "
            f"{float(row['distance_A']): .{decimals}f} "
            f"{float(row['angle_deg']): .6f} "
            f"{float(row['dihedral_deg']): .6f}"
        )

    return "\n".join(lines)


def _dist(a: Dict[str, Union[str, float]], b: Dict[str, Union[str, float]]) -> float:
    return math.sqrt(
        (float(a["x"]) - float(b["x"])) ** 2
        + (float(a["y"]) - float(b["y"])) ** 2
        + (float(a["z"]) - float(b["z"])) ** 2
    )


def _angle(a: Dict[str, Union[str, float]], b: Dict[str, Union[str, float]], c: Dict[str, Union[str, float]]) -> float:
    """Angle ABC in degrees."""
    import numpy as np

    va = np.array([float(a["x"]) - float(b["x"]), float(a["y"]) - float(b["y"]), float(a["z"]) - float(b["z"])])
    vc = np.array([float(c["x"]) - float(b["x"]), float(c["y"]) - float(b["y"]), float(c["z"]) - float(b["z"])])
    cosang = float(np.dot(va, vc) / (np.linalg.norm(va) * np.linalg.norm(vc)))
    cosang = max(-1.0, min(1.0, cosang))
    return math.degrees(math.acos(cosang))


def geometry_metrics(geometry: List[Dict[str, Union[str, float]]]) -> Dict[str, Optional[float]]:
    """
    Compute project-relevant distances/angles.

    For 3-atom water:
        O-H distances and H-O-H angle

    For 6-atom water dimer:
        O...O distance and shortest non-covalent H...O contact
    """
    metrics: Dict[str, Optional[float]] = {
        "OH1_A": None,
        "OH2_A": None,
        "HOH_deg": None,
        "OO_distance_A": None,
        "HO_hbond_distance_A": None,
    }

    if not geometry:
        return metrics

    oxy = [i for i, atom in enumerate(geometry) if atom["element"] == "O"]
    hyd = [i for i, atom in enumerate(geometry) if atom["element"] == "H"]

    if len(geometry) == 3 and len(oxy) == 1 and len(hyd) == 2:
        O = geometry[oxy[0]]
        H1 = geometry[hyd[0]]
        H2 = geometry[hyd[1]]
        metrics["OH1_A"] = _dist(O, H1)
        metrics["OH2_A"] = _dist(O, H2)
        metrics["HOH_deg"] = _angle(H1, O, H2)
        return metrics

    if len(geometry) >= 6 and len(oxy) >= 2 and len(hyd) >= 4:
        O1 = geometry[oxy[0]]
        O2 = geometry[oxy[1]]
        metrics["OO_distance_A"] = _dist(O1, O2)

        candidates: List[float] = []
        for hi in hyd:
            H = geometry[hi]
            for oi in oxy:
                O = geometry[oi]
                d = _dist(H, O)
                if d > 1.2:
                    candidates.append(d)

        metrics["HO_hbond_distance_A"] = min(candidates) if candidates else None
        return metrics

    return metrics


def infer_job_type(path: PathLike) -> str:
    """
    Infer job type from filename.

    Recommended names:
        01_monomer_opt.log
        02_dimer_opt.log
        03_cp_fragA.log
        04_cp_fragB.log
        05_dimer_freq.log
    """
    name = Path(path).name.lower()

    if "monomer" in name and "opt" in name:
        return "monomer_opt"
    if "dimer" in name and "opt" in name:
        return "dimer_opt"
    if "cp" in name and ("fraga" in name or "frag_a" in name or "fragmenta" in name):
        return "cp_fragA"
    if "cp" in name and ("fragb" in name or "frag_b" in name or "fragmentb" in name):
        return "cp_fragB"
    if "freq" in name:
        return "freq"
    if "sp" in name:
        return "single_point"

    return "unknown"


def read_orca_log(path: PathLike) -> Dict[str, object]:
    """
    Read one ORCA .log/.out file and return useful quantities.

    Important returned fields:
        geometry
        internal_coordinates
        final_energy_hartree
        optimization_converged
        terminated_normally
    """
    path = Path(path)
    text = _read_text(path)

    input_lines = _parse_input_lines(text)
    keyword_lines = _parse_keyword_lines(input_lines)

    method, basis_from_input = _infer_method_basis(keyword_lines)
    charge, multiplicity = _parse_charge_mult(text)

    geometry = _parse_final_geometry(text)
    internal_coordinates = _parse_final_internal_coordinates(text)

    dip = _parse_dipole_debye(text)

    result: Dict[str, object] = {
        "parser_version": PARSER_VERSION,
        "path": str(path),
        "filename": path.name,
        "parent": path.parent.name,
        "job_type": infer_job_type(path),
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": "THE OPTIMIZATION HAS CONVERGED" in text,
        "has_optimization": "Geometry Optimization Run" in text,
        "method": method,
        "basis": basis_from_input or _parse_basis_name(text),
        "basis_reported": _parse_basis_name(text),
        "auxj_basis": _parse_auxj_basis_name(text),
        "keyword_lines": " | ".join(keyword_lines),
        "charge": charge,
        "multiplicity": multiplicity,
        "n_atoms": _parse_natoms(text),
        "basis_dimension": _parse_basis_dimension(text),
        "final_energy_hartree": _parse_final_energy(text),
        "all_final_sp_energies_hartree": _parse_scf_energies(text),
        "runtime_seconds": _parse_runtime_seconds(text),
        "dipole_x_debye": dip[0] if dip else None,
        "dipole_y_debye": dip[1] if dip else None,
        "dipole_z_debye": dip[2] if dip else None,
        "dipole_magnitude_debye": math.sqrt(sum(x * x for x in dip)) if dip else None,
        "geometry": geometry,
        "internal_coordinates": internal_coordinates,
    }

    result.update(geometry_metrics(geometry))
    return result


def collect_orca_logs(root: PathLike, pattern: str = "**/*.log"):
    """Parse all ORCA logs under root into a pandas DataFrame."""
    if pd is None:
        raise ImportError("pandas is required for collect_orca_logs().")

    root = Path(root)
    rows = []

    for path in sorted(root.glob(pattern)):
        try:
            result = read_orca_log(path)
            row = dict(result)
            row.pop("geometry", None)
            row.pop("internal_coordinates", None)
            row.pop("all_final_sp_energies_hartree", None)
            rows.append(row)
        except Exception as exc:
            rows.append(
                {
                    "path": str(path),
                    "filename": path.name,
                    "parent": path.parent.name,
                    "job_type": infer_job_type(path),
                    "parse_error": str(exc),
                }
            )

    return pd.DataFrame(rows)


def geometry_to_xyz(geometry: List[Dict[str, Union[str, float]]], comment: str = "") -> str:
    """Return geometry as XYZ-format text."""
    lines = [str(len(geometry)), comment]

    for atom in geometry:
        lines.append(
            f"{str(atom['element']):2s} "
            f"{float(atom['x']): .10f} "
            f"{float(atom['y']): .10f} "
            f"{float(atom['z']): .10f}"
        )

    return "\n".join(lines) + "\n"


def write_xyz_from_log(log_path: PathLike, xyz_path: Optional[PathLike] = None) -> Path:
    """Extract final Cartesian geometry from an ORCA log and save it as an .xyz file."""
    log_path = Path(log_path)
    result = read_orca_log(log_path)
    geometry = result["geometry"]

    if xyz_path is None:
        xyz_path = log_path.with_suffix(".xyz")

    xyz_path = Path(xyz_path)
    xyz_path.write_text(geometry_to_xyz(geometry, comment=log_path.name))
    return xyz_path


def compute_water_dimer_cp(
    method: str,
    basis: str,
    monomer_log: PathLike,
    dimer_log: PathLike,
    fragA_log: PathLike,
    fragB_log: PathLike,
    label: Optional[str] = None,
) -> Dict[str, object]:
    """
    Compute uncorrected and CP-corrected water-dimer binding energies.

    Uses positive binding energies:
        D_e = -E_int

    Required logs:
        monomer_log : optimized isolated H2O
        dimer_log   : optimized (H2O)2
        fragA_log   : monomer A real + monomer B ghost at dimer geometry
        fragB_log   : monomer B real + monomer A ghost at dimer geometry
    """
    mono = read_orca_log(monomer_log)
    dim = read_orca_log(dimer_log)
    fa = read_orca_log(fragA_log)
    fb = read_orca_log(fragB_log)

    E_m = mono["final_energy_hartree"]
    E_d = dim["final_energy_hartree"]
    E_A = fa["final_energy_hartree"]
    E_B = fb["final_energy_hartree"]

    energies = {
        "E_monomer": E_m,
        "E_dimer": E_d,
        "E_A_ghost": E_A,
        "E_B_ghost": E_B,
    }
    missing = [name for name, value in energies.items() if value is None]
    if missing:
        raise ValueError(f"Missing energies: {missing}")

    E_m = float(E_m)
    E_d = float(E_d)
    E_A = float(E_A)
    E_B = float(E_B)

    E_int_uncorr = E_d - 2.0 * E_m
    E_int_cp = E_d - E_A - E_B

    D_uncorr_kcal = -E_int_uncorr * HARTREE_TO_KCAL_MOL
    D_cp_kcal = -E_int_cp * HARTREE_TO_KCAL_MOL
    bsse_kcal = D_uncorr_kcal - D_cp_kcal

    return {
        "label": label,
        "method": method,
        "basis": basis,
        "E_monomer_Ha": E_m,
        "E_dimer_Ha": E_d,
        "E_A_ghost_Ha": E_A,
        "E_B_ghost_Ha": E_B,
        "E_int_uncorr_Ha": E_int_uncorr,
        "E_int_CP_Ha": E_int_cp,
        "D_e_uncorr_kcalmol": D_uncorr_kcal,
        "D_e_CP_kcalmol": D_cp_kcal,
        "BSSE_correction_kcalmol": bsse_kcal,
        "D_e_uncorr_kJmol": D_uncorr_kcal * 4.184,
        "D_e_CP_kJmol": D_cp_kcal * 4.184,
        "BSSE_correction_kJmol": bsse_kcal * 4.184,
        "OO_distance_A": dim.get("OO_distance_A"),
        "HO_hbond_distance_A": dim.get("HO_hbond_distance_A"),
        "monomer_OH1_A": mono.get("OH1_A"),
        "monomer_OH2_A": mono.get("OH2_A"),
        "monomer_HOH_deg": mono.get("HOH_deg"),
        "monomer_normal": mono.get("terminated_normally"),
        "dimer_normal": dim.get("terminated_normally"),
        "fragA_normal": fa.get("terminated_normally"),
        "fragB_normal": fb.get("terminated_normally"),
        "dimer_optimization_converged": dim.get("optimization_converged"),
    }


def quick_print(result: Dict[str, object]) -> None:
    """Human-readable one-log summary."""
    print(f"Parser version: {result.get('parser_version')}")
    print(f"File: {result.get('filename')}")
    print(f"Job type: {result.get('job_type')}")
    print(f"Method/basis: {result.get('method')} / {result.get('basis')}")
    print(f"Terminated normally: {result.get('terminated_normally')}")
    print(f"Optimization converged: {result.get('optimization_converged')}")
    print(f"Final energy: {result.get('final_energy_hartree')} Eh")

    if result.get("OH1_A") is not None:
        print(f"O-H distances: {float(result.get('OH1_A')):.6f}, {float(result.get('OH2_A')):.6f} Å")
        print(f"H-O-H angle: {float(result.get('HOH_deg')):.4f} deg")

    if result.get("OO_distance_A") is not None:
        print(f"O...O distance: {float(result.get('OO_distance_A')):.6f} Å")
        print(f"H...O H-bond candidate: {float(result.get('HO_hbond_distance_A')):.6f} Å")

    if result.get("dipole_magnitude_debye") is not None:
        print(f"Dipole magnitude: {float(result.get('dipole_magnitude_debye')):.6f} D")
