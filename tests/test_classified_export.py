import csv
import gzip
import importlib.util
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "export_classified", Path(__file__).resolve().parents[1] / "decifr_bin/export_classified.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class ClassifiedExportTests(unittest.TestCase):
    def test_cases(self):
        records = {
            b"a": b"@a extra tags\nACGT\n+\nABCD\n",
            b"b": b"@b\nTCGA\n+\n9876\n",
            b"c": b"@c\nAAAA\n+\n!!!!\n",
        }
        cases = [
            (b"C\ta\t42\nU\tb\t0\nC\tc\t0\n", records[b"a"], 1, 1),
            (b"U\ta\t0\nU\tb\t0\nU\tc\t0\n", b"", 0, 0),
            (b"C\tc\t7\nC\tb\t1\nC\ta\t9\n", b"".join(records.values()), 3, 0),
        ]
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            with gzip.open(p/"reads.gz", "wb") as f:
                f.write(b"".join(records.values()))
            for table, expected, count, reclassified in cases:
                with self.subTest(table=table):
                    (p/"assign.tsv").write_bytes(table)
                    module.export(p/"reads.gz", p/"assign.tsv", p/"out.gz", p/"summary.tsv", "sample")
                    with gzip.open(p/"out.gz", "rb") as f:
                        self.assertEqual(f.read(), expected)
                    with (p/"summary.tsv").open() as f:
                        row = next(csv.DictReader(f, delimiter="\t"))
                    self.assertEqual(int(row["exported_reads"]), count)
                    self.assertEqual(int(row["c_flag_zero_taxid"]), reclassified)

    def test_invalid(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            for reads, table in [
                (b"@x\nAA\n+\n!!\n", b"C\tx\t1\nC\tx\t1\n"),
                (b"@x\nAA\n+\n!!\n", b"C\ty\t1\n"),
                (b"@x\nAA\n+\n!!\n", b"C\tx\t1\nC\ty\t1\n"),
                (b"@x\nAA\n+\n!\n", b"C\tx\t1\n"),
                (b"@x\nAA\n+\n!!\n@x\nAA\n+\n!!\n", b"C\tx\t1\n"),
                (b"@x\nAA\n+\n!!\n", b"C\tx\tno\n"),
            ]:
                with self.subTest(table=table, reads=reads):
                    with gzip.open(p/"reads.gz", "wb") as f:
                        f.write(reads)
                    (p/"assign.tsv").write_bytes(table)
                    with self.assertRaises(ValueError):
                        module.export(p/"reads.gz", p/"assign.tsv", p/"out.gz", p/"summary.tsv", "sample")


if __name__ == "__main__":
    unittest.main()
