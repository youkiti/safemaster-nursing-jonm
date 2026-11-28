"""Standard-library self-tests; run with python3 -I <this file>."""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import unicodedata
import unittest
import xml.etree.ElementTree as ET
import zipfile


SCRIPT = Path(__file__).with_name("jonm_r1_G_raw_extract.py")
COLUMNS = ["事例ID", "治療の程度", "発生時間帯"] + [
    f"{stem}_{i}"
    for stem in ("直前１週間の当直・夜勤回数", "直前１週間の勤務時間")
    for i in range(1, 11)
]
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def column_name(number):
    result = ""
    while number:
        number, remainder = divmod(number - 1, 26)
        result = chr(65 + remainder) + result
    return result


class ExtractTest(unittest.TestCase):
    def setUp(self):
        output = SCRIPT.parent.parent / "output"
        output.mkdir(exist_ok=True)
        self.temp = tempfile.TemporaryDirectory(dir=output)
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.xlsx = self.directory / "tiny.xlsx"
        self.out = self.directory / "synth_jonm_r1_G_raw_codes.csv"

    def workbook(self, headers=None, shared=True, invalid_row=False):
        headers = COLUMNS if headers is None else headers
        sheet = ET.Element(NS + "worksheet")
        data = ET.SubElement(sheet, NS + "sheetData")
        header = ET.SubElement(data, NS + "row", r="1")
        strings = ET.Element(NS + "sst")
        for i, name in enumerate(headers):
            text = unicodedata.normalize("NFD", name)
            # Leave gaps between columns and cross the Z/AA boundary.
            cell = ET.SubElement(header, NS + "c", r=f"{column_name(2 * i + 1)}1",
                                 t="s" if shared else "inlineStr")
            if shared:
                ET.SubElement(cell, NS + "v").text = str(i)
                si = ET.SubElement(strings, NS + "si")
            else:
                si = ET.SubElement(cell, NS + "is")
            ET.SubElement(si, NS + "t").text = text
            phonetic = ET.SubElement(si, NS + "rPh")
            ET.SubElement(phonetic, NS + "t").text = "ignored"
        si = ET.SubElement(strings, NS + "si")
        ET.SubElement(si, NS + "t").text = "case-001"
        row = ET.SubElement(data, NS + "row", r="2")
        for i, value in enumerate(["case-001", "4", "13", "8", ".", None, "", "01.250"]):
            if value is None:
                continue
            cell = ET.SubElement(row, NS + "c", r=f"{column_name(2 * i + 1)}2")
            if i == 0 and shared:
                cell.set("t", "s")
                ET.SubElement(cell, NS + "v").text = str(len(headers))
            elif i in (0, 4):
                cell.set("t", "inlineStr")
                inline = ET.SubElement(cell, NS + "is")
                ET.SubElement(inline, NS + "t").text = value
            elif value:
                ET.SubElement(cell, NS + "v").text = value
        ET.SubElement(data, NS + "row", r="3")
        if invalid_row:
            row = ET.SubElement(data, NS + "row", r="4")
            cell = ET.SubElement(row, NS + "c", r="A4", t="s")
            ET.SubElement(cell, NS + "v").text = "not-an-index"
        with zipfile.ZipFile(self.xlsx, "w") as archive:
            archive.writestr("xl/workbook.xml", (
                '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
                '<sheets><sheet name="検証シート" sheetId="7" r:id="rId9"/></sheets></workbook>'
            ))
            archive.writestr("xl/_rels/workbook.xml.rels", (
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId9" Target="worksheets/custom.xml" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet"/>'
                '</Relationships>'
            ))
            archive.writestr("xl/worksheets/custom.xml", ET.tostring(sheet))
            if shared:
                archive.writestr("xl/sharedStrings.xml", ET.tostring(strings))

    def run_extract(self, sheet="検証シート", out=None):
        return subprocess.run(
            [sys.executable, "-I", str(SCRIPT), "--xlsx", str(self.xlsx),
             "--sheet", sheet, "--out", str(out or self.out)],
            capture_output=True, text=True, check=False,
        )

    def test_raw_cells_and_metadata(self):
        self.workbook()
        result = self.run_extract()
        self.assertEqual(result.returncode, 0, result.stderr)
        with self.out.open(encoding="utf-8", newline="") as source:
            rows = list(csv.reader(source))
        self.assertEqual(rows[0], COLUMNS)
        self.assertEqual(rows[1], ["case-001", "4", "13", "8", "", "", "", "01.250"] + [""] * 15)
        self.assertEqual(rows[2], [""] * 23)
        self.assertNotIn(b"\r", self.out.read_bytes())
        self.assertIn("rows written: 2", result.stdout)
        self.assertIn("sheet: 検証シート", result.stdout)
        self.assertIn(hashlib.sha256(self.xlsx.read_bytes()).hexdigest(), result.stdout)
        self.assertEqual(list(self.directory.glob("*.tmp")), [])

    def test_inline_only_workbook(self):
        self.workbook(shared=False)
        result = self.run_extract(out=self.directory / "prod_jonm_r1_G_raw_codes.csv")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_missing_and_duplicate_headers(self):
        for headers in (COLUMNS[:-1], COLUMNS + [COLUMNS[1]]):
            with self.subTest(headers=headers):
                self.workbook(headers)
                result = self.run_extract()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Missing or duplicate header", result.stderr)
                self.assertFalse(self.out.exists())

    def test_missing_sheet(self):
        self.workbook()
        result = self.run_extract(sheet="存在しない")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Sheet name", result.stderr)

    def test_output_directory_required(self):
        self.workbook()
        # A forbidden path is checked before any file is created.
        result = self.run_extract(out=SCRIPT.parent / "forbidden.csv")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("output/", result.stderr)
        self.assertFalse((SCRIPT.parent / "forbidden.csv").exists())

    def test_output_basename_required(self):
        self.workbook()
        forbidden = self.directory / "raw.csv"
        result = self.run_extract(out=forbidden)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output basename must be", result.stderr)
        self.assertFalse(forbidden.exists())

    def test_failed_extraction_preserves_destination(self):
        original = b"existing destination"
        self.out.write_bytes(original)
        for headers, invalid_row in ((COLUMNS[:-1], False), (COLUMNS, True)):
            with self.subTest(invalid_row=invalid_row):
                # The invalid row fails after writing the header and data to the temporary file.
                self.workbook(headers, invalid_row=invalid_row)
                result = self.run_extract()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Extraction failed:", result.stderr)
                self.assertEqual(self.out.read_bytes(), original)
                self.assertEqual(list(self.directory.glob("*.tmp")), [])


if __name__ == "__main__":
    unittest.main()
