"""Minimal .xlsx dumper (no openpyxl). Usage: python -I scripts/read_xlsx.py <file.xlsx>"""
import re
import sys
import zipfile

z = zipfile.ZipFile(sys.argv[1])
ss = []
if "xl/sharedStrings.xml" in z.namelist():
    ss = [re.sub(r"<[^>]+>", "", s) for s in re.findall(r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode(), re.S)]
for n in sorted(x for x in z.namelist() if x.startswith("xl/worksheets/sheet")):
    print("==", n)
    for row in re.findall(r"<row[^>]*>(.*?)</row>", z.read(n).decode(), re.S):
        out = []
        for attr, inner in re.findall(r"<c ([^>]*?)(?:/>|>(.*?)</c>)", row, re.S):
            v = re.search(r"<v>(.*?)</v>", inner or "")
            t = re.search(r't="(\w+)"', attr)
            val = v.group(1) if v else re.sub(r"<[^>]+>", "", inner or "")
            if t and t.group(1) == "s" and v:
                val = ss[int(val)]
            out.append(val)
        print(" | ".join(out))
