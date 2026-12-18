"""Project path registry stored in a JSON file.

The JSON file has two sections:
  roots   - base directories, e.g. {"clean": "/data/clean", "output": "/data/out"}
  entries - named path templates containing {part}, relative to a chosen root
"""
import json
from pathlib import Path


class PathRegistry:
    def __init__(self, file="paths.json"):
        self.file = Path(file)
        if self.file.exists():
            self.cfg = json.loads(self.file.read_text(encoding="utf-8"))
        else:
            self.cfg = {"roots": {}, "entries": {}}

    def _save(self):
        self.file.write_text(
            json.dumps(self.cfg, indent=2, ensure_ascii=False), encoding="utf-8"
        )

    # ---------- adding / modifying ----------

    def set_root(self, name, path):
        """Set or change a base directory."""
        self.cfg["roots"][name] = str(path)
        self._save()

    def add(self, name, template=None, root="output", kind="file", overwrite=False):
        """Add an entry.

        template  - template relative to the root; defaults to
                    '{part}/{part}_<name>.h5ad'
        kind      - 'file' (single path) or 'glob' (list of matching files)
        overwrite - required to change an existing entry
        """
        if template is None:
            template = "{part}/{part}_" + name + ".h5ad"
        if kind not in ("file", "glob"):
            raise ValueError("kind must be 'file' or 'glob'")
        new = {"root": root, "template": template, "kind": kind}
        old = self.cfg["entries"].get(name)
        if old is not None:  # keep part limits and per-part overrides
            for k in ("parts", "overrides"):
                if k in old:
                    new[k] = old[k]
        if old == new:
            return  # identical entry already exists, do nothing
        if old is not None and not overwrite:
            raise ValueError(
                f"'{name}' already exists: {old}. Use overwrite=True to change it."
            )
        self.cfg["entries"][name] = new
        self._save()

    def set_override(self, name, part, template, root=None):
        """Use a different path for one part (e.g. DRN); other parts unchanged."""
        e = self.cfg["entries"][name]
        e.setdefault("overrides", {})[part] = {
            "template": template, "root": root or e["root"]
        }
        self._save()

    def remove_override(self, name, part):
        self.cfg["entries"][name].get("overrides", {}).pop(part, None)
        self._save()

    def limit_to(self, name, parts):
        """Make the entry exist only for the given parts (None = all parts)."""
        e = self.cfg["entries"][name]
        if parts is None:
            e.pop("parts", None)
        else:
            e["parts"] = [parts] if isinstance(parts, str) else list(parts)
        self._save()

    def remove(self, name):
        del self.cfg["entries"][name]
        self._save()

    # ---------- reading ----------

    @property
    def names(self):
        return list(self.cfg["entries"])

    def get(self, name, part):
        """Return a path (str), or a list of paths for kind='glob'."""
        if name not in self.cfg["entries"]:
            raise KeyError(f"No entry '{name}'. Available: {self.names}")
        e = self.cfg["entries"][name]
        if "parts" in e and part not in e["parts"]:
            raise KeyError(f"'{name}' is only defined for: {e['parts']}")
        e = {**e, **e.get("overrides", {}).get(part, {})}  # per-part override
        if e["root"] not in self.cfg["roots"]:
            raise KeyError(f"No root '{e['root']}'. Use set_root().")
        root = Path(self.cfg["roots"][e["root"]])
        pattern = e["template"].format(part=part)
        if e["kind"] == "glob":
            return sorted(str(p) for p in root.glob(pattern))
        return str(root / pattern)

    def as_dict(self, parts):
        """Old structure: {name: {part: path}}."""
        out = {}
        for n, e in self.cfg["entries"].items():
            ps = [p for p in parts if p in e.get("parts", parts)]
            if ps:
                out[n] = {p: self.get(n, p) for p in ps}
        return out
