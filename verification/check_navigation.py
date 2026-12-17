"""Repository-local Markdown destinations and reading-map consistency, offline."""
from pathlib import Path
import re
import sys
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
PAGES = sorted([ROOT / "README.md", ROOT / "llms.txt", *ROOT.glob("*/*.md")])
LINK = re.compile(r"\]\(([^)\s]+)\)")
FORMULA = re.compile(r"\$\x60([^\x60\n]+)\x60\$|\x60{3}math\n([\s\S]*?)\n\x60{3}")
HEADING = re.compile(r"^#{1,6} (.+)$", re.M)


def anchors(s):
    auto = {re.sub(r"[^\w -]", "", name.lower()).replace(" ", "-")
            for name in HEADING.findall(s)}
    return auto | set(re.findall(r'<a id="([^"]+)"', s))


def main():
    errors = []
    links, formulas = 0, 0
    docs = {p: p.read_text(encoding="utf8") for p in PAGES}
    edges = {p: set() for p in PAGES}
    for p, content in docs.items():
        if content.count(chr(96)*3) % 2:
            errors.append(f"{p.name} has an unclosed fence")
        if "$" in FORMULA.sub("", content):
            errors.append(f"{p.name} has an unpaired or nonstandard math delimiter")
        formulas += len(FORMULA.findall(content))
        for dest in LINK.findall(content):
            if dest.startswith(("https://", "mailto:")):
                continue
            path, _, anchor = unquote(dest).partition("#")
            target = (p.parent / path).resolve() if path else p
            links += 1
            if not target.is_relative_to(ROOT) or not target.is_file():
                errors.append(f"{p.name} missing file {dest}")
            elif anchor and anchor not in anchors(docs.get(target, "")):
                errors.append(f"{p.name} missing anchor {dest}")
            elif target in docs:
                edges[p].add(target)
    reached, todo = set(), [ROOT / "README.md"]
    while todo:
        page = todo.pop()
        if page not in reached:
            reached.add(page)
            todo.extend(edges[page])
    errors.extend(f"orphan page {p}" for p in set(PAGES) - reached)
    ids = re.findall(r"^### (\d+)\. ", docs[ROOT/"learning/milestones.md"], re.M)
    if list(map(int, ids)) != list(range(1, 31)):
        errors.append("expected milestones numbered 1 through 30 in order")
    references = docs[ROOT/"references/README.md"]
    bib = (ROOT/"references/references.bib").read_text(encoding="utf8")
    for ref in set(re.findall(r"arxiv\.org/abs/([^\s)]+)", references)):
        if re.sub(r"v\d+$", "", ref) not in bib:
            errors.append(f"missing bibliography entry for {ref}")
    if errors:
        sys.exit("\n".join(errors))
    print(f"{len(PAGES)} pages, {links} local links, {formulas} math expressions, "
          "30 milestones. Navigation passed.")


if __name__ == "__main__":
    main()
