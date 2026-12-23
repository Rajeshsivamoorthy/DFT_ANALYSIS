#!/usr/bin/env python3
"""Run the Multiwfn steps of an ORCA DFT study (closed-shell molecules only).

Usage:   python run_multiwfn.py job.out --multiwfn "C:/Multiwfn/Multiwfn.exe"
Needs:   job.out, job.xyz and job.molden.input (from: orca_2mkl job -molden)
         in the same folder. matplotlib is optional (energy diagram).
Output:  a folder job_results/ with final_report.txt, cubes, ESP values, descriptors, figure
         and ChimeraX scripts.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ISO_MO = 0.02      # orbital isovalue
ISO_RHO = 0.001    # density surface for MESP (a.u.)
ESP_RANGE = 0.03   # MESP colour range, +/- a.u.


def read_text(path):
    raw = path.read_bytes()
    # Windows PowerShell 5 redirection writes UTF-16
    enc = "utf-16" if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else "utf-8"
    return raw.decode(enc, errors="ignore")


def orbital_energies(text):
    if "ORCA TERMINATED NORMALLY" not in text:
        print("WARNING: ORCA did not report normal termination.")
    if "SPIN DOWN ORBITALS" in text:
        sys.exit("Open-shell (unrestricted) output is not supported.")
    rows = []
    for line in text.split("ORBITAL ENERGIES")[-1].splitlines():
        m = re.match(r"\s*(\d+)\s+(\d\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", line)
        if m:
            rows.append((int(m[1]), float(m[2]), float(m[4])))
        elif rows:
            break
    occupied = [i for i, r in enumerate(rows) if r[1] > 1.9]
    if not occupied or occupied[-1] + 1 >= len(rows):
        sys.exit("Could not find HOMO and LUMO in the ORCA output.")
    return rows[occupied[-1]], rows[occupied[-1] + 1]


def descriptors(homo, lumo, out):
    eh, el = homo[2], lumo[2]
    ip, ea = -eh, -el
    chi, eta = (ip + ea) / 2, (ip - ea) / 2
    values = [
        ("HOMO (eV)", eh), ("LUMO (eV)", el), ("Gap (eV)", el - eh),
        ("Ionisation potential I (eV)", ip), ("Electron affinity A (eV)", ea),
        ("Electronegativity chi (eV)", chi), ("Chemical potential mu (eV)", -chi),
        ("Hardness eta (eV)", eta), ("Softness S (1/eV)", 1 / (eta)),
        ("Electrophilicity omega (eV)", chi**2 / (2 * eta)),
        ("Delta N max", chi / eta),
        ("omega minus (eV)", (3 * ip + ea) ** 2 / (16 * (ip - ea))),
        ("omega plus (eV)", (ip + 3 * ea) ** 2 / (16 * (ip - ea))),
    ]
    with open(out / "descriptors.csv", "w", encoding="utf-8") as f:
        f.write("descriptor,value\n")
        for name, v in values:
            f.write(f"{name},{v:.4f}\n")
            print(f"  {name:30s}{v:10.4f}")
    return values


def multiwfn(exe, molden, commands, out, log_name):
    """Feed menu choices to Multiwfn and save what it prints."""
    env = dict(os.environ, Multiwfnpath=str(exe.parent))  # for settings.ini
    result = subprocess.run(
        [str(exe), str(molden)], input="\n".join(commands) + "\n",
        cwd=out, env=env, capture_output=True, text=True,
        errors="ignore", timeout=6 * 3600)
    log = result.stdout + result.stderr
    (out / log_name).write_text(log, encoding="utf-8")
    return log


def make_cube(exe, molden, out, choice, produced, target, points):
    (out / produced).unlink(missing_ok=True)
    (out / target).unlink(missing_ok=True)
    log_name = f"log_{Path(target).stem}.txt"
    # 5 = grid data, choice = function, 4 = set points, 2 = export cube
    grid = ["4", f"{points},{points},{points}"]
    multiwfn(exe, molden, ["5", *choice, *grid, "2", "0", "q"], out, log_name)
    if not (out / produced).exists():
        sys.exit(f"Multiwfn did not create {produced}. See {out / log_name}")
    (out / produced).replace(out / target)
    # cube header lines 4-6 begin with the number of points along each axis
    header = (out / target).read_text(errors="ignore").splitlines()[3:6]
    size = " x ".join(str(abs(int(h.split()[0]))) for h in header)
    print(f"  {target} done, grid {size}")
    return size


def surface_analysis(exe, molden, out):
    log = multiwfn(exe, molden, ["12", "0", "-1", "-1", "q"], out,
                   "esp_surface_analysis.txt")
    # keep everything from the first result line up to Multiwfn's next menu
    hit = re.search(r"(?im)^.*(number of surface minima|global surface minimum|"
                    r"summary of surface analysis).*$", log)
    if not hit:
        sys.exit("Surface analysis failed. See esp_surface_analysis.txt")
    block = log[hit.start():]
    menu = re.search(r"(?m)^\s*-1\s+Return", block)
    return (block[:menu.start()] if menu else block).rstrip()


def write_report(orca_out, homo, lumo, values, mesp, esp_grid, out):
    lines = ["DFT RESULTS", "=" * 60, f"ORCA output: {orca_out.name}",
             f"Orbitals (ORCA numbering): HOMO {homo[0]}, LUMO {lumo[0]}", "",
             "FRONTIER ORBITALS AND DESCRIPTORS", "-" * 60]
    lines += [f"{name:34s}{v:12.4f}" for name, v in values]
    lines += ["", "Koopmans-type estimates: I = -E(HOMO), A = -E(LUMO).",
              "", f"MESP ON THE {ISO_RHO} a.u. DENSITY SURFACE (from Multiwfn)",
              "-" * 60, f"ESP cube grid: {esp_grid}", mesp, ""]
    (out / "final_report.txt").write_text("\n".join(lines), encoding="utf-8")


def energy_diagram(eh, el, out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: energy diagram skipped")
        return
    fig, ax = plt.subplots(figsize=(3.5, 4.5))
    for e, name, col in [(eh, "HOMO", "navy"), (el, "LUMO", "darkred")]:
        ax.hlines(e, 0.2, 0.8, color=col, lw=3)
        ax.text(0.85, e, f"{name}\n{e:.2f} eV", va="center")
    ax.annotate("", (0.5, el), (0.5, eh), arrowprops=dict(arrowstyle="<->"))
    ax.text(0.53, (eh + el) / 2, f"\u0394E = {el - eh:.2f} eV")
    ax.set_xlim(0, 1.3)
    ax.set_xticks([])
    ax.set_ylabel("Energy (eV)")
    ax.margins(y=0.15)
    fig.tight_layout()
    fig.savefig(out / "levels.png", dpi=600)


def chimerax_scripts(out):
    start = "close session\nopen molecule.xyz\n"
    end = "set bgColor white\nsave {}.png supersample 3\n"
    for name in ("homo", "lumo"):
        (out / f"{name}.cxc").write_text(
            start + f"open {name}.cub\n"
            f"volume #2 level {ISO_MO} color blue level {-ISO_MO} color red\n"
            + end.format(name))
    (out / "mesp.cxc").write_text(
        start + "open density.cub\nopen totesp.cub\n"
        f"volume #2 level {ISO_RHO}\nvolume #3 hide\n"
        f"color sample #2 map #3 palette {-ESP_RANGE},red:0,white:{ESP_RANGE},blue\n"
        f"key red:{-ESP_RANGE} white:0 blue:{ESP_RANGE}\n" + end.format("mesp"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("orca_out", type=Path, help="ORCA output, e.g. job.out")
    ap.add_argument("--multiwfn", default="Multiwfn", help="path to Multiwfn")
    ap.add_argument("--points", default=100, type=int,
                    help="cube grid points along each of X, Y, Z (default 100)")
    args = ap.parse_args()

    orca_out = args.orca_out.resolve()
    stem = orca_out.with_suffix("")
    molden = Path(f"{stem}.molden.input")
    xyz = Path(f"{stem}.xyz")
    found = shutil.which(args.multiwfn) or args.multiwfn
    exe = Path(found).resolve()
    for p in (orca_out, molden, xyz, exe):
        if not p.is_file():
            sys.exit(f"File not found: {p}")

    out = Path(f"{stem}_results")
    out.mkdir(exist_ok=True)
    shutil.copy(xyz, out / "molecule.xyz")

    print("1. Descriptors")
    homo, lumo = orbital_energies(read_text(orca_out))
    values = descriptors(homo, lumo, out)
    energy_diagram(homo[2], lumo[2], out)

    print("2. Cube files")
    # Multiwfn counts orbitals from 1, ORCA from 0
    for orb, name in ((homo, "homo"), (lumo, "lumo")):
        make_cube(exe, molden, out, ["4", str(orb[0] + 1)],
                  "MOvalue.cub", f"{name}.cub", args.points)
    make_cube(exe, molden, out, ["1"], "density.cub", "density.cub", args.points)
    esp_grid = make_cube(exe, molden, out, ["12"], "totesp.cub", "totesp.cub", args.points)

    print("3. MESP surface values (kcal/mol)")
    mesp = surface_analysis(exe, molden, out)
    print(mesp)
    write_report(orca_out, homo, lumo, values, mesp, esp_grid, out)

    chimerax_scripts(out)
    print(f"\nFinished. Report: {out / 'final_report.txt'}")


if __name__ == "__main__":
    main()
