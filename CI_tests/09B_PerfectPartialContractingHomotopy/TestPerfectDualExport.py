#!/usr/bin/env python3
"""Test HAP's real loader without modifying the user's HAP installation.

Example:
  python3 TestPerfectDualExport.py --gap-root "$HOME/gap;/opt/gap-4.15.1"
"""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def mirror_except(source, destination, exception):
    destination.mkdir(parents=True)
    for entry in source.iterdir():
        if entry.name != exception:
            (destination / entry.name).symlink_to(entry.resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hap-dir", type=Path, default=Path.home() / "gap/pkg/hap")
    parser.add_argument("--gap-root", help="Additional GAP roots, separated by semicolons")
    parser.add_argument("--gap", default="gap")
    args = parser.parse_args()
    source = args.hap_dir.resolve()
    if not (source / "PackageInfo.g").is_file():
        parser.error("--hap-dir must point to a HAP package directory")
    with tempfile.TemporaryDirectory(prefix="perfect-dual-export-") as temporary:
        root = Path(temporary)
        target = root / "pkg/hap"
        mirror_except(source, target, "lib")
        mirror_except(source / "lib", target / "lib", "Perturbations")
        mirror_except(source / "lib/Perturbations", target / "lib/Perturbations", "Gcomplexes")
        complexes = target / "lib/Perturbations/Gcomplexes"
        mirror_except(source / "lib/Perturbations/Gcomplexes", complexes, None)
        # Empty root-list entries preserve GAP's compiled-in default roots.
        roots = str(root) + ";" + (args.gap_root or "")
        command = (
            "PerfectDualExportTestDirectory := " + json.dumps(str(complexes)) + "; "
            'Read("TestPerfectDualExport.g");'
        )
        subprocess.run(
            [args.gap, "-q", "-l", roots, "-c", command],
            cwd=Path(__file__).resolve().parent,
            check=True,
        )
        # A separate process must need only HAP, with no exporter globals.
        standalone = """
OnBreak := function() ForceQuitGap(1); end;
if LoadPackage("hap")<>true then Error("HAP failed to load"); fi;
if IsBoundGlobal("PerfectDualGLNZCellData") then Error("Unexpected exporter dependency"); fi;
C := fail;
for n in [2,3,4] do
    K := ContractibleGcomplex(Concatenation("SL",String(n),"ZperfectDualTest"));;
    expected := [[1,1],[1,1,2,1],[2,2,2,4,4,3,1]][n-1];;
    if List([0..Length(expected)-1],K!.dimension)<>expected then
        Error("Standalone cell counts differ");
    fi;
    if n=3 then
        C := TensorWithIntegers(FreeGResolution(K,5));;
        if List([0..4],d -> Homology(C,d))<>[[0],[],[2,2],[12,12],[2]] then
            Error("Standalone homology differs");
        fi;
    fi;
od;
QUIT;
"""
        subprocess.run(
            [args.gap, "-q", "-l", roots, "-c", standalone],
            cwd=root,
            check=True,
        )


if __name__ == "__main__":
    main()
