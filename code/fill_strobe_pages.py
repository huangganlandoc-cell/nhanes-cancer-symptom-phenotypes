"""Fill the Page column of the STROBE checklist from a built manuscript file.

The checklist ships with that column blank because page numbers only exist once the manuscript has
been laid out. This paginates the built .docx with Microsoft Word (build_docx.word_pdf, so that the pages
match the file submitted), finds the page each heading, figure caption and table caption falls on, and
resolves every "Where reported" entry against that index.

    python3 code/fill_strobe_pages.py submission/Scientific_Reports/02_Manuscript.docx out.md
"""
import re, sys, tempfile
from pathlib import Path

import build_docx

SI = "Supplementary Information"
# "Where reported" entries that name a paragraph rather than a heading are located by a sentence in that paragraph
# (matched case-insensitively in the paginated text); the checklist itself shows only the entry.
ANCHORS = {
    "introduction, final paragraph": ["we therefore applied latent class analysis"],
    "discussion, first paragraph": ["hazard ratios of the three symptom classes"],
    "discussion, limitations paragraph": ["cancer and symptoms were self-reported at a single examination"],
    "discussion, final paragraph": ["pooled cohorts that administer the full phq-9"],
    "results: participants, excluded survivors": ["excluded for incomplete symptom data"],
    "discussion, earlier analyses of this survey": ["the two earlier analyses of this survey that combined"],
}


def page_lines(pdf):
    """The printed lines of each page, rebuilt from word positions. Line numbers in the left margin are dropped:
    plain text extraction splices them into the headings and sentences of a line-numbered manuscript."""
    import fitz  # PyMuPDF
    pages = []
    with fitz.open(str(pdf)) as doc:
        for page in doc:
            words = page.get_text("words")
            text_left = min((w[0] for w in words if not w[4].isdigit()), default=0)
            rows = {}
            for w in words:
                if w[4].isdigit() and w[2] < text_left - 2:
                    continue
                yc = (w[1] + w[3]) / 2
                key = next((k for k in rows if abs(k - yc) < 3), yc)
                rows.setdefault(key, []).append(w)
            pages.append([" ".join(w[4] for w in sorted(rows[k], key=lambda w: w[0])) for k in sorted(rows)])
    return pages


def page_index(docx_path):
    """{heading or caption label -> first page it appears on}, 1-based, from the PDF rendering."""
    with tempfile.TemporaryDirectory() as tmp:
        pdf = Path(tmp) / (Path(docx_path).stem + ".pdf")
        pages = page_lines(build_docx.word_pdf(docx_path, pdf))
    # Word breaks lines only at spaces and real hyphens, so a hyphen at a line end is kept
    index = {"\x00pages": [re.sub(r"\s+", " ", "\n".join(p).replace("-\n", "-")).lower() for p in pages]}
    for n, lines in enumerate(pages, start=1):
        for line in (l.strip() for l in lines):
            cap = re.match(r"^((?:Figure|Table) \d+)\.", line)
            key = cap.group(1) if cap else line
            if key and len(key) < 80:
                index.setdefault(key.lower(), n)
            run_in = re.match(r"^([A-Z][A-Za-z ,]{2,60})\.\s", line)   # run-in heading such as "Funding. ..."
            if run_in:
                index.setdefault(run_in.group(1).lower(), n)
    return index


def resolve(where, index, si=SI):
    """'Methods: Statistical analysis; Discussion, final paragraph' -> '5, 9'."""
    if where.strip() in {"-", ""}:
        return "-"
    pages, supplementary = [], False
    for token in where.split(";"):
        anchors = ANCHORS.get(token.strip().lower())
        if anchors:
            texts = index["\x00pages"]
            for anchor in anchors:
                hit = next((n for n, p in enumerate(texts, start=1) if anchor in p), None)
                if hit is None:                  # sentence split across a page break: its opening words
                    head = " ".join(anchor.split()[:4])
                    hit = next((n for n, p in enumerate(texts, start=1) if head in p), None)
                if hit is not None:
                    pages.append(hit)
            continue
        t = re.sub(r"^(Methods|Results|Discussion|Declarations):\s*", "", token.strip())
        t = t.split(",")[0].strip()
        t = re.sub(r"\s*\(.*\)$", "", t)
        if re.search(r"(?:Table|Figure|Fig\.)s?\s+S\d", t):
            supplementary = True
            continue
        if t.lower() == "title":
            pages.append(1)
            continue
        hit = index.get(t.lower())
        if hit is None:                       # headings are cited by their opening words
            cands = [v for k, v in index.items() if k.startswith(t.lower())]
            hit = min(cands) if cands else None
        if hit is None and token.strip().split(":")[0] in {"Methods", "Results", "Discussion"}:
            hit = index.get(token.strip().split(":")[0].lower())
        if hit is not None:
            pages.append(hit)
    out = ", ".join(str(p) for p in sorted(set(pages)))
    return f"{out}; {si}" if supplementary and out else (si if supplementary else out)


def fill(md_text, docx_path, si=SI):
    """si: how this journal names the supplementary file (e.g. 'Additional file 1')."""
    index = page_index(docx_path)
    out, unresolved = [], []
    for line in md_text.split("\n"):
        cells = [c.strip() for c in line.strip().strip("|").split("|")] if line.startswith("|") else None
        if cells and len(cells) == 5 and cells[0] not in {"Item", "---"}:
            cells[4] = resolve(cells[3], index, si)
            if not cells[4]:
                unresolved.append(cells[0])
            line = "| " + " | ".join(cells) + " |"
        out.append(line)
    assert not unresolved, f"no page found for STROBE items {unresolved}"
    text = "\n".join(out)
    return text.replace(" and should be filled in once it is paginated for submission", "")


if __name__ == "__main__":
    src = Path("supporting/STROBE_checklist_EN.md").read_text(encoding="utf-8")
    text = fill(src, sys.argv[1])
    Path(sys.argv[2]).write_text(text, encoding="utf-8")
    print(f"wrote {sys.argv[2]}")
    for line in text.split("\n"):
        if line.startswith("|"):
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            if len(c) == 5:
                print(f"  {c[0]:>4}  {c[3][:58]:<58}  {c[4]}")
