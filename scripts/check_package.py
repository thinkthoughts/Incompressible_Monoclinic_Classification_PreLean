"""Check reader links, licensing metadata and the map from calculations to replay logs."""
import csv
from collections import Counter
from pathlib import Path
import re
import fitz
from replay import jobs

if not __debug__:
    raise SystemExit("Enable assertions.")
root = Path(__file__).resolve().parents[1]
documents = [root / x for x in ("README.md", "LICENSE.md", "research/README.md", "verification/README.md")]
documents += sorted((root / "docs").rglob("*.md"))
links = 0
with fitz.open(root / "release/Monoclinic.pdf") as pdf:
    for doc in documents:
        for link in re.findall(r"\]\(([^)]+)\)", doc.read_text(encoding="utf-8")):
            if link.startswith(("https://", "http://", "mailto:")):
                continue
            base, _, anchor = link.partition("#")
            dest = (doc.parent / base).resolve()
            assert dest.is_relative_to(root) and dest.exists(), (doc, link)
            if anchor.startswith("page="):
                assert dest == root / "release/Monoclinic.pdf"
                assert 1 <= int(anchor[5:]) <= len(pdf)
            links += 1
    # Test PDF offsets against actual printed page labels and section landmarks.
    for page, label, phrase in [
        (6, "i", "Preface from the Human Author"), (38, "35", "Classification at a glance"),
        (49, "46", "Figure 25"), (50, "47", "Figure 26"), (52, "49", "Figure 27"),
        (53, "50", "Theorem 14.1"), (70, "67", "Figure 36"), (85, "82", "Theorem 28.1"),
        (89, "86", "Part V"), (112, "109", "Figure 66"), (132, "129", "37.2"),
        (339, "336", "Independent review pending"), (340, "337", "Concluding Remarks"),
    ]:
        p = pdf[page - 1]
        assert p.get_label() == label and phrase in " ".join(p.get_text().split()), (label, phrase)
        assert f"release/Monoclinic.pdf#page={page})" in (root / "README.md").read_text()
readme = (root / "README.md").read_text()
assert readme.count("https://monoclinic-deformation-atlas.leapingmedal8.chatgpt.site)") >= 2
assert "https://github.com/johndtuesday/Ericksen_Classification)" in readme
for code in ("Apache-2.0", "CC-BY-4.0"):
    assert (root / "LICENSES" / (code + ".txt")).is_file()
    assert f"license: {code}" in (root / "CITATION.cff").read_text()
print(f"{links} local Markdown links, 13 PDF landmarks and both license entries checked.")

def rows(name):
    with (root / "docs/registers" / (name + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t"))[1:]

runs = {k: (path, int(n)) for k, path, n, h in rows("replay_runs")}
entries = rows("replays")
assert set(jobs) == set(runs) == {r[0] for r in entries}
for group, planned in jobs.items():
    path, count = runs[group]
    assert path == f"docs/replays/{group}.txt" and count == len(planned)
    log = (root / path).read_text()
    calls = re.findall(r"^(\S+) python -Bu (.+)$", log, re.M)
    assert calls == planned, (group, calls)
    recorded = []
    for r in entries:
        if r[0] != group:
            continue
        _, directory, command, *_, driver, transcript, status = r
        assert transcript == path and status == "exit 0"
        assert driver == "verification/" + directory + "/" + command.split()[0]
        assert (root / driver).is_file()
        for arg in command.split()[1:]:
            assert (root / "verification" / directory / arg).exists(), (group, arg)
        recorded.append((directory, command))
    if group in ("check", "lines", "supplement"):
        nested = [tuple(x.replace(" ", "/").split("/")) for x in re.findall(r"^RUN (.+)$", log, re.M)]
        assert nested == [tuple(x.replace(" ", "/").split("/")) for x in re.findall(r"^PASS (.+)$", log, re.M)]
        calls = [(d, f + ".py" + (" ../T ../M" if d == "U" and f == "audit" else "")) for d, f in nested]
    assert Counter(recorded) == Counter(calls), (group, recorded, calls)
print(f"{len(entries)} calculation entries agree with {sum(map(len, jobs.values()))} top-level commands in {len(jobs)} groups.")
