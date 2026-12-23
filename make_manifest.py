"""Writes files.json, the list of files collected by the "Download everything" button."""
import json
from pathlib import Path

root = Path(__file__).resolve().parent
files = sorted(p.relative_to(root).as_posix() for p in root.rglob("*")
               if p.is_file() and not any(x.startswith((".", "__")) for x in p.relative_to(root).parts))
(root / "files.json").write_text(json.dumps(sorted({*files, "files.json"}), indent=0) + "\n")
print(len(files), "files")
