"""Build the reader PDF with its versioned verification supplement."""

import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
STEM = "five-player-nash-bounds"
CERTIFICATE = "five-player-nash-certificate-v1.zip"
CERTIFICATE_FILES = (
    "README.txt", "boxes-191.json", "payoffs-189.json", "payoffs-191.json",
    "payoffs-boundary.json", "payoffs-three-facets.json", "verify_boxes.py",
    "verify_boxes_taylor.py", "verify_cube_patterns.py", "verify_three_facets.py",
    "verify_two_rows.py",
)


def build_certificate():
    target = ROOT / "output" / "supplements" / CERTIFICATE
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as staging:
        archive = Path(staging) / CERTIFICATE
        with ZipFile(archive, "w") as bundle:
            for name in CERTIFICATE_FILES:
                # Stored entries and fixed metadata give the same bytes on every rebuild.
                entry = ZipInfo(f"checks/{name}", date_time=(2026, 12, 2, 0, 0, 0))
                entry.create_system = 3
                entry.external_attr = 0o100644 << 16
                bundle.writestr(entry, (ROOT / "checks" / name).read_bytes())
        if target.exists():
            if archive.read_bytes() != target.read_bytes():
                raise SystemExit(f"The checks differ from the frozen {CERTIFICATE}. "
                                 "Use a new certificate version for changed contents.")
        else:
            archive.replace(target)
    return target


def main():
    paper = ROOT / "paper"
    target = ROOT / "output" / "pdf" / (STEM + ".pdf")
    target.parent.mkdir(parents=True, exist_ok=True)
    certificate = build_certificate()
    with TemporaryDirectory(prefix="binary-nash-latex-") as location:
        build = Path(location)
        command = [
            "pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
            "-halt-on-error", "-file-line-error", f"-output-directory={build}",
            STEM + ".tex",
        ]
        previous = None
        for passes in range(1, 6):
            result = subprocess.run(command, cwd=paper, capture_output=True, text=True)
            if result.returncode:
                raise SystemExit(result.stdout[-4500:] + result.stderr)
            state = tuple((build / (STEM + ext)).read_bytes() for ext in (".aux", ".out"))
            if state == previous:
                break
            previous = state
        else:
            raise SystemExit("Cross-references did not settle.")
        log = (build / (STEM + ".log")).read_text(errors="replace")
        issues = [line for line in log.splitlines()
                  if "LaTeX Warning:" in line or "Overfull " in line
                  or "Package hyperref Warning:" in line]
        if issues:
            print("\n".join(issues))
        if "undefined references" in log or "undefined citations" in log:
            raise SystemExit("A cross-reference or citation is unresolved.")
        pdf = build / (STEM + ".pdf")
        info = subprocess.check_output(["pdfinfo", pdf], text=True)
        pages = int(re.search(r"(?m)^Pages:\s+(\d+)", info)[1])
        shutil.copyfile(pdf, target)
    version = subprocess.check_output(["pdflatex", "--version"], text=True).splitlines()[0]
    record = {"source": f"paper/{STEM}.tex", "output": str(target.relative_to(ROOT)),
              "certificate": str(certificate.relative_to(ROOT)),
              "compiler": version, "passes": passes, "pages": pages, "warnings": issues}
    (paper / "build-record.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"{target.relative_to(ROOT)} ({pages} pages)")


if __name__ == "__main__":
    main()
