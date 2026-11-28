"""Stream the raw missingness codes from an r19 workbook into output/."""

import argparse
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath
import tempfile
import unicodedata
import xml.etree.ElementTree as ET
import zipfile


COLUMNS = ["事例ID", "治療の程度", "発生時間帯"] + [
    f"{stem}_{i}"
    for stem in ("直前１週間の当直・夜勤回数", "直前１週間の勤務時間")
    for i in range(1, 11)
]
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def string_text(element):
    # Only display text, excluding phonetic annotations (rPh).
    return "".join(
        child.text or ""
        for part in element
        for child in ([part] if part.tag == NS + "t" else
                      part.findall(NS + "t") if part.tag == NS + "r" else [])
    )


def sheet_path(archive, name):
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    ids = [s.attrib[REL_ID] for s in workbook.iter(NS + "sheet")
           if s.attrib.get("name") == name]
    if len(ids) != 1:
        raise ValueError(f"Sheet name must match exactly once: {name}")
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    for rel in rels:
        if rel.attrib.get("Id") == ids[0]:
            if rel.attrib.get("TargetMode") == "External":
                raise ValueError("External worksheet relationship is unsupported")
            target = rel.attrib["Target"]
            return str(PurePosixPath(target.lstrip("/")) if target.startswith("/")
                       else PurePosixPath("xl") / target)
    raise ValueError(f"Worksheet relationship not found: {name}")


def shared_strings(archive):
    if "xl/sharedStrings.xml" not in archive.namelist():
        return []
    strings = []
    with archive.open("xl/sharedStrings.xml") as source:
        events = ET.iterparse(source, events=("start", "end"))
        _, root = next(events)
        for event, element in events:
            if event == "end" and element.tag == NS + "si":
                strings.append(string_text(element))
                element.clear()
                root.clear()
    return strings


def cell_text(cell, strings):
    kind = cell.attrib.get("t")
    if kind == "inlineStr":
        inline = cell.find(NS + "is")
        value = string_text(inline) if inline is not None else ""
    else:
        value = cell.findtext(NS + "v", default="")
        if kind == "s" and value:
            value = strings[int(value)]
    return "" if value == "." else value


def extract(xlsx, sheet, out):
    out = Path(out).resolve()
    output_directory = Path(__file__).resolve().parent.parent / "output"
    if not out.is_relative_to(output_directory.resolve()):
        raise ValueError("Output CSV must be inside this project's output/ directory")
    if out.name not in ("prod_jonm_r1_G_raw_codes.csv", "synth_jonm_r1_G_raw_codes.csv"):
        raise ValueError("Output basename must be prod_jonm_r1_G_raw_codes.csv or "
                         "synth_jonm_r1_G_raw_codes.csv")
    if out == Path(xlsx).resolve():
        raise ValueError("Output must differ from input")
    rows = 0
    temporary = None
    try:
        with zipfile.ZipFile(xlsx) as archive:
            member = sheet_path(archive, sheet)
            strings = shared_strings(archive)
            with archive.open(member) as source:
                events = ET.iterparse(source, events=("start", "end"))
                selected = None
                sheet_data = None
                writer = None
                output = None
                try:
                    for event, element in events:
                        if event == "start" and element.tag == NS + "sheetData":
                            sheet_data = element
                        if event != "end" or element.tag != NS + "row":
                            continue
                        cells = {}
                        for cell in element.findall(NS + "c"):
                            column = "".join(c for c in cell.attrib["r"] if c.isalpha())
                            cells[column] = cell_text(cell, strings)
                        if selected is None:
                            if element.attrib.get("r") != "1":
                                raise ValueError("Header must be row 1")
                            headers = {}
                            for column, value in cells.items():
                                name = unicodedata.normalize("NFC", value)
                                headers.setdefault(name, []).append(column)
                            bad = [name for name in COLUMNS if len(headers.get(name, [])) != 1]
                            if bad:
                                raise ValueError("Missing or duplicate header: " + ", ".join(bad))
                            selected = [headers[name][0] for name in COLUMNS]
                            out.parent.mkdir(parents=True, exist_ok=True)
                            output = tempfile.NamedTemporaryFile(
                                mode="w", encoding="utf-8", newline="", dir=out.parent,
                                suffix=".tmp", delete=False,
                            )
                            temporary = Path(output.name)
                            writer = csv.writer(output, lineterminator="\n")
                            writer.writerow(COLUMNS)
                        else:
                            writer.writerow([cells.get(column, "") for column in selected])
                            rows += 1
                        element.clear()
                        if sheet_data is not None:
                            sheet_data.clear()
                    if selected is None:
                        raise ValueError("Header row 1 not found")
                finally:
                    if output is not None:
                        output.close()
        digest = hashlib.sha256()
        with open(xlsx, "rb") as source:
            for block in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(block)
        os.replace(temporary, out)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    print(f"rows written: {rows}\nsheet: {sheet}\nsha256: {digest.hexdigest()}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xlsx", required=True)
    parser.add_argument("--sheet", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    try:
        extract(args.xlsx, args.sheet, args.out)
    except (ValueError, KeyError, OSError, zipfile.BadZipFile, ET.ParseError) as error:
        parser.exit(1, f"Extraction failed: {error}\n")


if __name__ == "__main__":
    main()
