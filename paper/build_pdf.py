#!/usr/bin/env python3
"""Gera paper/paper.pdf a partir de paper/paper.md (subconjunto de Markdown).

Uso: uv run --with reportlab python paper/build_pdf.py
"""

from __future__ import annotations

import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    Image,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(__file__).resolve().parent
MD = ROOT / "paper.md"
PDF = ROOT / "paper.pdf"

FONTS = {
    "DejaVuSerif": "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
    "DejaVuSerif-Bold": "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
    "DejaVuSerif-Italic": "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf",
    "DejaVuSerif-BoldItalic": "/usr/share/fonts/truetype/liberation/LiberationSerif-BoldItalic.ttf",
    "DejaVuSansMono": "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "DejaVuSansMono-Bold": "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf",
}


def register_fonts() -> None:
    for name, path in FONTS.items():
        pdfmetrics.registerFont(TTFont(name, path))
    pdfmetrics.registerFontFamily(
        "DejaVuSerif",
        normal="DejaVuSerif",
        bold="DejaVuSerif-Bold",
        italic="DejaVuSerif-Italic",
        boldItalic="DejaVuSerif-BoldItalic",
    )
    pdfmetrics.registerFontFamily(
        "DejaVuSansMono",
        normal="DejaVuSansMono",
        bold="DejaVuSansMono-Bold",
        italic="DejaVuSansMono",
        boldItalic="DejaVuSansMono-Bold",
    )


TITLE = ParagraphStyle("Title", fontName="DejaVuSerif-Bold", fontSize=15.5, leading=18.5, spaceAfter=8)
META = ParagraphStyle(
    "Meta", fontName="DejaVuSerif", fontSize=9, leading=12, textColor=colors.HexColor("#444444"), spaceAfter=6
)
H2 = ParagraphStyle("H2", fontName="DejaVuSerif-Bold", fontSize=12.2, leading=15, spaceBefore=12, spaceAfter=5)
H3 = ParagraphStyle("H3", fontName="DejaVuSerif-Bold", fontSize=10.6, leading=13.5, spaceBefore=8, spaceAfter=3)
BODY = ParagraphStyle(
    "Body", fontName="DejaVuSerif", fontSize=9.6, leading=13.6, alignment=TA_JUSTIFY, spaceAfter=5.5
)
BULLET = ParagraphStyle("Bullet", parent=BODY, leftIndent=14, bulletIndent=3, spaceAfter=3)
NUMBERED = ParagraphStyle("Numbered", parent=BODY, leftIndent=16, firstLineIndent=-13, spaceAfter=3)
CAPTION = ParagraphStyle(
    "Caption",
    fontName="DejaVuSerif-Italic",
    fontSize=8.4,
    leading=11,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#333333"),
    spaceBefore=3,
    spaceAfter=10,
)
REF = ParagraphStyle(
    "Ref",
    parent=BODY,
    fontSize=8.8,
    leading=12,
    alignment=TA_LEFT,
    leftIndent=16,
    firstLineIndent=-16,
    spaceAfter=3.5,
)
CELL = ParagraphStyle("Cell", fontName="DejaVuSerif", fontSize=7.6, leading=9.6)
CELL_HEAD = ParagraphStyle("CellHead", fontName="DejaVuSerif-Bold", fontSize=7.6, leading=9.6)


def escape(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def inline(text: str) -> str:
    text = escape(text)
    pieces = re.split(r"(`[^`]+`)", text)
    rendered = []
    for piece in pieces:
        if len(piece) >= 2 and piece.startswith("`") and piece.endswith("`"):
            rendered.append(f'<font face="DejaVuSansMono" size="8.3">{piece[1:-1]}</font>')
            continue
        piece = re.sub(r"\*\*(.+?)\*\*", lambda m: f"<b>{m.group(1)}</b>", piece)
        piece = re.sub(r"(?<!\*)\*(?!\*)(.+?)(?<!\*)\*(?!\*)", lambda m: f"<i>{m.group(1)}</i>", piece)
        rendered.append(piece)
    return "".join(rendered)


def is_separator(cells: list[str]) -> bool:
    return all(re.fullmatch(r":?-{2,}:?", cell.replace(" ", "")) for cell in cells if cell)


def split_row(line: str) -> list[str]:
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [cell.strip() for cell in line.split("|")]


def build_table(lines: list[str], width: float) -> list:
    rows = [split_row(line) for line in lines]
    alignments = None
    data_rows = []
    for index, row in enumerate(rows):
        if index == 1 and is_separator(row):
            alignments = row
            continue
        data_rows.append(row)
    columns = max(len(row) for row in data_rows)
    for row in data_rows:
        row.extend([""] * (columns - len(row)))
    # Largura mínima para não partir palavras (4,4 pt por caractere + padding),
    # e o restante distribuído proporcionalmente ao conteúdo de cada coluna.
    minimums = []
    preferred = []
    for column in range(columns):
        cells = [data_rows[r][column] for r in range(len(data_rows))]
        longest_word = max((len(word) for cell in cells for word in cell.split()), default=4)
        minimums.append(longest_word * 4.4 + 8.0)
        lengths = [len(cell) for cell in cells]
        preferred.append(max(sum(lengths) / max(len(lengths), 1), 5.0))
    available = width - sum(minimums)
    if available <= 0:
        col_widths = [width * m / sum(minimums) for m in minimums]
    else:
        total_preferred = sum(preferred)
        col_widths = [m + available * p / total_preferred for m, p in zip(minimums, preferred)]
    table_data = []
    for r, row in enumerate(data_rows):
        style = CELL_HEAD if r == 0 else CELL
        table_data.append([Paragraph(inline(cell), style) for cell in row])
    table = Table(table_data, colWidths=col_widths, repeatRows=1, hAlign="LEFT")
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8eef5")),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#9aa7b5")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
            ]
        )
    )
    return [table, Spacer(1, 7)]


def build_story(width: float) -> list:
    lines = MD.read_text(encoding="utf-8").splitlines()
    story: list = []
    index = 0
    current_section = ""
    while index < len(lines):
        line = lines[index].rstrip()
        stripped = line.strip()
        if not stripped:
            index += 1
            continue
        if stripped == "---":
            index += 1
            continue
        if stripped.startswith("```"):
            index += 1
            code_lines = []
            while index < len(lines) and not lines[index].strip().startswith("```"):
                code_lines.append(lines[index])
                index += 1
            index += 1
            story.append(
                Paragraph(
                    "<br/>".join(escape(code) for code in code_lines),
                    ParagraphStyle("Code", fontName="DejaVuSansMono", fontSize=7.6, leading=10, spaceAfter=6),
                )
            )
            continue
        if stripped.startswith("|"):
            table_lines = []
            while index < len(lines) and lines[index].strip().startswith("|"):
                table_lines.append(lines[index])
                index += 1
            story.extend(build_table(table_lines, width))
            continue
        image_match = re.fullmatch(r"!\[(.*)\]\((.*)\)", stripped)
        if image_match:
            alt, relative = image_match.groups()
            image_path = ROOT / relative
            reader = ImageReader(str(image_path))
            pixel_width, pixel_height = reader.getSize()
            image_width = width
            image_height = image_width * pixel_height / pixel_width
            story.append(Image(str(image_path), width=image_width, height=image_height))
            story.append(Paragraph(inline(alt), CAPTION))
            index += 1
            continue
        if stripped.startswith("# "):
            story.append(Paragraph(inline(stripped[2:]), TITLE))
            index += 1
            continue
        if stripped.startswith("## "):
            current_section = stripped[3:]
            story.append(Paragraph(inline(current_section), H2))
            index += 1
            continue
        if stripped.startswith("### "):
            story.append(Paragraph(inline(stripped[4:]), H3))
            index += 1
            continue
        if stripped.startswith("- "):
            while index < len(lines) and lines[index].strip().startswith("- "):
                item = lines[index].strip()[2:]
                story.append(Paragraph(inline(item), BULLET, bulletText="•"))
                index += 1
            story.append(Spacer(1, 3))
            continue
        if re.match(r"^\d+\.\s", stripped):
            while index < len(lines) and re.match(r"^\d+\.\s", lines[index].strip()):
                story.append(Paragraph(inline(lines[index].strip()), NUMBERED))
                index += 1
            story.append(Spacer(1, 3))
            continue
        if stripped.startswith("**Autor:**") or stripped.startswith("**Código,"):
            story.append(Paragraph(inline(stripped), META))
            index += 1
            continue
        if current_section == "Referências" and stripped.startswith("["):
            story.append(Paragraph(inline(stripped), REF))
            index += 1
            continue
        story.append(Paragraph(inline(stripped), BODY))
        index += 1
    return story


def on_page(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont("DejaVuSerif", 7.5)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawRightString(A4[0] - 2 * cm, 1.15 * cm, str(doc.page))
    canvas.restoreState()


def main() -> None:
    register_fonts()
    doc = BaseDocTemplate(
        str(PDF),
        pagesize=A4,
        leftMargin=2 * cm,
        rightMargin=2 * cm,
        topMargin=1.8 * cm,
        bottomMargin=1.8 * cm,
        title="chaosgraph: análise de séries caóticas com teoria dos grafos",
        author="Luis Bento Alves",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame], onPage=on_page)])
    doc.build(build_story(doc.width))
    print("PDF gerado:", PDF)


if __name__ == "__main__":
    main()
