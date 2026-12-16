"""Molecfit recipe parameters, read from esorex itself so every option of the installed version is known."""
import re
import subprocess
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory

from .molecfit import CONFIG, ESO

RECIPES = ("molecfit_model", "molecfit_calctrans", "molecfit_correct")


def parse_rc(text):
    """esorex .rc text -> {NAME: (value, description)}; the description is the comment block just
    above a setting. Values stay strings, as esorex takes them."""
    params, doc = {}, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("#"):
            if not line.startswith("# --"):
                doc.append(line.lstrip("#").strip())
        elif "=" in line:
            name, value = line.split("=", 1)
            params[name.strip()] = (value.strip().strip('"'), " ".join(doc))
            doc = []
        else:
            doc = []
    return params


@cache
def eso_params(recipe):
    """{NAME: (ESO default, description)} for every parameter the installed recipe accepts."""
    with TemporaryDirectory() as folder:
        rc = Path(folder) / f"{recipe}.rc"
        subprocess.run([ESO / "bin/esorex", f"--create-config={rc}", recipe],
                       cwd = folder, check = True, capture_output = True)
        return parse_rc(rc.read_text())


def defaults(recipe):
    """{NAME: value}: ESO defaults overlaid with MolecFast's config/molecfit/<recipe>.rc."""
    values = {name: value for name, (value, _) in eso_params(recipe).items()}
    values.update({name: value for name, (value, _) in parse_rc((CONFIG / f"{recipe}.rc").read_text()).items()})
    return values


if __name__ == "__main__":
    sample = '# --A\n# first line\n# second\nA=TRUE\n\n# --B\nB="x y"\n'
    assert parse_rc(sample) == {"A": ("TRUE", "first line second"), "B": ("x y", "")}
    assert parse_rc('# File: x\n\nA="1"\nB="2"\n') == {"A": ("1", ""), "B": ("2", "")}
    for recipe in RECIPES:
        known, ours = eso_params(recipe), parse_rc((CONFIG / f"{recipe}.rc").read_text())
        assert not set(ours) - set(known), f"{recipe}: unknown in our .rc: {set(ours) - set(known)}"
        lines = [l for l in (CONFIG / f"{recipe}.rc").read_text().splitlines() if "=" in l and not l.startswith("#")]
        assert len(ours) == len(lines), (recipe, len(ours), len(lines))
        print(recipe, len(known), "parameters,", len(ours), "set by MolecFast: ok")
