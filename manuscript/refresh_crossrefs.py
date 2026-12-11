"""Refresh the companion-document reference numbers after compiling both documents."""
import re
from pathlib import Path

main = Path("Rental_disconnect47.tex")
online = Path("Rental_disconnect47_online.tex")
for source, companion, target in [(main, online, "main"), (online, main, "online")]:
    refs = set(re.findall(r"\\companionref\{([^}]+)\}", source.read_text()))
    aux = companion.with_suffix(".aux").read_text()
    numbers = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", aux))
    lines = [r"\expandafter\def\csname companion@" + key + r"\endcsname{" + numbers[key] + "}" for key in sorted(refs)]
    Path(target + "_crossrefs.tex").write_text("\n".join(lines) + "\n")
