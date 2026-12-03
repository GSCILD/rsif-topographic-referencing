#!/usr/bin/env python3
"""Minimal markdown -> standalone HTML for the RSIF manuscript."""
import html, re, sys
from pathlib import Path

src = Path(sys.argv[1])
out = Path(sys.argv[2])
lines = src.read_text(encoding="utf-8").splitlines()


def inline(s):
    s = html.escape(s, quote=False)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*(.+?)\*", r"<em>\1</em>", s)
    return s


body = []
i = 0
while i < len(lines):
    ln = lines[i].rstrip()
    if not ln.strip():
        i += 1
        continue
    if ln.strip() == "---":
        body.append("<hr/>")
        i += 1
        continue
    m = re.match(r"^(#{1,4})\s+(.*)$", ln)
    if m:
        lvl = len(m.group(1))
        body.append(f"<h{lvl}>{inline(m.group(2))}</h{lvl}>")
        i += 1
        continue
    if ln.lstrip().startswith("|"):
        rows = []
        while i < len(lines) and lines[i].lstrip().startswith("|"):
            rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
        rows = [r for r in rows if not all(re.fullmatch(r":?-{2,}:?", c) for c in r)]
        if rows:
            head, rest = rows[0], rows[1:]
            t = ["<table><thead><tr>" + "".join(f"<th>{inline(c)}</th>" for c in head) + "</tr></thead><tbody>"]
            for r in rest:
                t.append("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>")
            t.append("</tbody></table>")
            body.append("\n".join(t))
        continue
    # paragraph: join until next block marker
    para = [ln.strip()]
    i += 1
    while i < len(lines):
        nxt = lines[i].rstrip()
        if (not nxt.strip() or nxt.strip() == "---" or re.match(r"^#{1,4}\s", nxt)
                or nxt.lstrip().startswith("|")):
            break
        para.append(nxt.strip())
        i += 1
    body.append(f"<p>{inline(' '.join(para))}</p>")

doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"/>
<title>RSIF manuscript</title>
<style>
@page {{ size: A4; margin: 22mm 20mm; }}
body {{ font-family: "Times New Roman", Times, serif; font-size: 11pt; line-height: 1.55; color: #111; }}
h1 {{ font-size: 18pt; line-height: 1.25; margin: 0 0 18pt; }}
h2 {{ font-size: 14pt; margin: 20pt 0 8pt; border-bottom: 1px solid #bbb; padding-bottom: 3pt; }}
h3 {{ font-size: 12pt; margin: 14pt 0 6pt; }}
p {{ margin: 0 0 8pt; text-align: justify; }}
hr {{ border: 0; border-top: 1px solid #ccc; margin: 12pt 0; }}
table {{ border-collapse: collapse; width: 100%; margin: 10pt 0 14pt; font-size: 9.5pt; }}
th, td {{ border: 1px solid #999; padding: 4pt 5pt; vertical-align: top; }}
th {{ background: #f2f2f2; text-align: left; }}
</style></head><body>
{chr(10).join(body)}
</body></html>"""
out.write_text(doc, encoding="utf-8")
print(f"wrote {out} ({len(doc)} chars)")
