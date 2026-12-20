# SPDX-License-Identifier: LGPL-2.1-or-later
"""Compare unmodified-master and contact-enabled CLI stock runway traces."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

PROPS = ("position/h-sl-ft", "velocities/v-north-fps", "velocities/v-east-fps",
         "velocities/v-down-fps", "attitude/phi-rad", "attitude/theta-rad",
         "attitude/psi-rad", *(f"gear/unit[{i}]/WOW" for i in range(3)))


def replay(exe, root, script, dest):
    cmd = [str(exe), f"--root={root}", f"--script={script}",
           f"--outputlogfile={dest}", "--nohighlight"]
    run = subprocess.run(cmd, cwd=dest.parent, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=90)
    if run.returncode or b"End:" not in run.stdout:
        raise RuntimeError(f"run did not complete: {exe}, {script.name}; exit={run.returncode:#x}\n"
                           +run.stdout[-2000:].decode(errors="replace"))
    return dest.read_bytes()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("stock_exe", "candidate_exe", "source_root"):
        parser.add_argument(name, type=lambda path: Path(path).resolve(strict=True))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in ("c172_runway_at_rest_cg_shift", "b737_runway_new"):
            tree = ET.parse(args.source_root / "scripts" / f"{name}.xml")
            if tree.getroot().find("output") is not None:
                raise ValueError(f"unexpected existing output in {name}")
            sink = ET.SubElement(tree.getroot(), "output", name="state.csv", type="CSV", rate="60")
            for prop in PROPS:
                ET.SubElement(sink, "property").text = prop
            script = folder / f"{name}.xml"
            tree.write(script, encoding="utf-8", xml_declaration=True)
            baseline = replay(args.stock_exe,args.source_root,script,folder/"stock.csv")
            candidate = replay(args.candidate_exe,args.source_root,script,folder/"candidate.csv")
            rows = len(candidate.splitlines())-1
            if rows<2 or candidate!=baseline:
                raise RuntimeError(f"{name}: state traces differ or empty ({rows} samples)")
            print(f"{name}: {rows} identical rows; SHA256 {hashlib.sha256(candidate).hexdigest()}")


if __name__ == "__main__":
    main()
