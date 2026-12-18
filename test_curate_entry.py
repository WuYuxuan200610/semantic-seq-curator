"""curate.py 入口与独立复核回归测试（标准 unittest）。

运行：python -m unittest discover -s . -p "test_*.py"
或：  python test_curate_entry.py

使用合成小 CSV，不依赖真实用户数据。重点验证：
- 输出全部落在目标字母表内（能进模型输入口）；
- 模型表与账本/拒绝清单分离；
- 占位符、gap drop、unknown drop 时对齐注释列同步；
- 原长失配行整行隔离，不静默截断；
- validate_model_ready.py --raw-input 能独立回读原始输入做端到端复核。
"""
import contextlib
import csv
import io
import json
import os
import tempfile
import unittest

from curate import (
    ALPHABET_PROFILES,
    CurateInputError,
    _parser,
    clean_sequence,
    discover_sequence_columns,
    infer_sequence_type,
    main,
    restore_aligned_column,
    run,
)
import validate_model_ready as validator


def all_in(seq, alphabet):
    return set(seq) <= ALPHABET_PROFILES[alphabet]["allowed"]


class CurateCoreTests(unittest.TestCase):
    def test_type_inference(self):
        self.assertEqual(infer_sequence_type("ACGTNacgt"), "dna")
        self.assertEqual(infer_sequence_type("ACGUNacgu"), "rna")
        self.assertEqual(infer_sequence_type("ACGRN"), "nucleic")
        self.assertEqual(infer_sequence_type("ACGTU"), "nucleic_mixed")
        self.assertEqual(infer_sequence_type("MKTFUISVAKBOXZUO"), "protein")

    def test_strict_alphabets_and_iupac_keep(self):
        mixed_clean, _, _, mixed_alpha = clean_sequence("ACGTUacgtu")
        self.assertEqual(mixed_clean, "ACGTUACGTU")
        self.assertTrue(all_in(mixed_clean, mixed_alpha))

        prot_raw = "MKTNuobxj*.-"
        prot_clean, prot_stats, prot_type, prot_alpha = clean_sequence(prot_raw)
        self.assertEqual(prot_type, "protein")
        self.assertTrue(all_in(prot_clean, prot_alpha))
        self.assertEqual(prot_clean, "MKTNXXXXXXXX")
        self.assertEqual(prot_stats["U→X"], 1)
        self.assertEqual(prot_stats["O→X"], 1)
        self.assertEqual(prot_stats["B→X"], 1)
        self.assertEqual(prot_stats["J→X"], 1)
        self.assertEqual(prot_stats["*→X"], 1)
        self.assertEqual(prot_stats["gap→fallback"], 2)

        dna_raw = "ACGTNacgt-*[ 2]*"
        dna_clean, dna_stats, dna_type, dna_alpha = clean_sequence(dna_raw)
        self.assertEqual(dna_type, "dna")
        self.assertTrue(all_in(dna_clean, dna_alpha))
        self.assertEqual(dna_clean, "ACGTNACGTNNN")
        self.assertEqual(dna_stats["占位符→fallback×k"], 1)
        self.assertNotIn("*[", dna_clean)
        self.assertEqual(dna_stats["gap→fallback"], 1)
        self.assertNotIn("-", dna_clean)

        amb_clean, amb_stats, _, amb_alpha = clean_sequence("ACGTRYWSNACGT")
        self.assertEqual(amb_clean, "ACGTNNNNNACGT")
        self.assertTrue(all_in(amb_clean, amb_alpha))
        self.assertEqual(amb_stats["R→N"], 1)
        self.assertEqual(amb_stats["Y→N"], 1)
        self.assertEqual(amb_stats["W→N"], 1)

        keep_clean, _, _, keep_alpha = clean_sequence(
            "ACGTRYWSNACGT", alphabet="dna-iupac")
        self.assertEqual(keep_clean, "ACGTRYWSNACGT")
        self.assertTrue(all_in(keep_clean, keep_alpha))

    def test_drop_modes_and_placeholder_modes(self):
        drop_clean, drop_stats, _, drop_alpha = clean_sequence(
            "ACGT-ACGT", gaps="drop")
        self.assertEqual(drop_clean, "ACGTACGT")
        self.assertTrue(all_in(drop_clean, drop_alpha))
        self.assertEqual(drop_stats["gap(删除)"], 1)

        drop2_clean, _, _, drop2_alpha = clean_sequence(
            "ACGT!ACGT", unknown="drop")
        self.assertEqual(drop2_clean, "ACGTACGT")
        self.assertTrue(all_in(drop2_clean, drop2_alpha))

        zero_clean, zero_stats, _, _ = clean_sequence("ACGU*[ 0]*ACGU")
        self.assertEqual(zero_clean, "ACGUACGU")
        self.assertEqual(zero_stats["占位符还原字符数"], 0)

        dna_raw = "ACGTNacgt-*[ 2]*"
        kept_clean, kept_stats, _, _ = clean_sequence(
            dna_raw, placeholder_mode="keep")
        self.assertIn("*[ 2]*", kept_clean)
        self.assertEqual(kept_stats["占位符(保留·人工复核)"], 1)

        with self.assertRaises(ValueError):
            clean_sequence("ACGT", alphabet="not-an-alphabet")

    def test_alignment_sync(self):
        self.assertEqual(
            restore_aligned_column("ACGU*[19]*ACGU", "ACGU~~~~~~ACGU"),
            "ACGU" + "~" * 19 + "ACGU")
        self.assertEqual(
            restore_aligned_column("ACGU*[19]*ACGU", "SHORT"), "SHORT")

        # --gaps drop 必须同步删掉注释列对应位置
        self.assertEqual(
            restore_aligned_column("ACGU-ACGUA", "((((.)))))", gaps="drop"),
            "(((()))))")
        # --unknown drop 同理
        self.assertEqual(
            restore_aligned_column("ACGU!ACGUA", "((((.)))))",
                                   unknown="drop"),
            "(((()))))")


class CurateEndToEndTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._RNA_SEQ = "ACGUNACGUNACGUNACGUNacgu*[ 2]*"
        prefix = "<<((....))>>"
        cls.sample = [{
            "id": f"item-{i}",
            "dna_seq": "ACGTNACGTNACGTNACGTNacgt-",
            "rna_seq": cls._RNA_SEQ,
            "protein_seq": "MKTFUISVAKBOXZUOMKNP*",
            "note": "this is not sequence data for machine learning",
            "structure": prefix + "." * (len(cls._RNA_SEQ) - len(prefix)),
        } for i in range(6)]
        cls.fields = list(cls.sample[0])

    def _write_csv(self, path, rows, fields=None):
        fields = fields or list(rows[0])
        with open(path, "w", encoding="utf-8-sig", newline="") as dst:
            writer = csv.DictWriter(dst, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    def test_auto_detection_does_not_misidentify(self):
        candidates = discover_sequence_columns(self.fields, self.sample)
        names = {item["column"] for item in candidates}
        self.assertEqual(names, {"dna_seq", "rna_seq", "protein_seq"})
        self.assertNotIn("note", names)
        self.assertNotIn("structure", names)
        self.assertNotIn("id", names)

    def test_end_to_end_table_ledger_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = os.path.join(tmp, "mini.csv")
            self._write_csv(source, self.sample, self.fields)
            out_dir = os.path.join(tmp, "out")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                code = main([source, "--out", out_dir, "--align-col", "structure"])
            self.assertEqual(code, 0)
            self.assertIn("通过", stdout.getvalue())

            with open(os.path.join(out_dir, "curation_summary.json"),
                      encoding="utf-8") as src:
                summary = json.load(src)
            self.assertEqual(set(summary["sequence_columns"]),
                             {"dna_seq", "rna_seq", "protein_seq"})
            self.assertTrue(summary["alphabet_check"]["passed"])
            self.assertGreater(summary["alphabet_check"]["checked_chars"], 0)
            self.assertGreater(summary["placeholders_seen"], 0)
            self.assertGreater(summary["chars_restored"], 0)
            self.assertEqual(summary["rows_cleaned"], 6)
            self.assertEqual(summary["rows_rejected"], 0)
            self.assertFalse(summary["output_table"]["contains_raw_sequence_columns"])

            with open(os.path.join(out_dir, "cleaned.csv"),
                      encoding="utf-8-sig", newline="") as src:
                reader = csv.DictReader(src)
                rows = list(reader)
                out_fields = reader.fieldnames
            row = rows[0]

            # 纯模型表：列名与输入一致；不保留脏原列、不内嵌账本
            self.assertEqual(out_fields, self.fields)
            self.assertNotIn("rna_seq_curated", out_fields)
            self.assertNotIn("curation_summary", out_fields)
            self.assertFalse(any(c.endswith("_curated") for c in out_fields))

            leaks = []
            for r in rows:
                for col in summary["sequence_columns"]:
                    allowed = ALPHABET_PROFILES[
                        (summary["columns"][col]["alphabets"] and
                         list(summary["columns"][col]["alphabets"])[0])]["allowed"]
                    leaks += [c for c in (r.get(col) or "") if c not in allowed]
            self.assertEqual(leaks, [])
            self.assertNotIn("-", row["dna_seq"])
            self.assertFalse(set(row["protein_seq"]) & set("BJZUO*"))
            self.assertIn("NN", row["rna_seq"])
            self.assertNotIn("*[", row["rna_seq"])
            self.assertEqual(len(row["structure"]), len(row["rna_seq"]))
            self.assertIn("(", row["structure"])

            ledger_path = os.path.join(out_dir, "curation_ledger.jsonl")
            with open(ledger_path, encoding="utf-8") as src:
                ledger = [json.loads(line) for line in src if line.strip()]
            self.assertEqual(len(ledger), 6)
            self.assertTrue(all(rec["status"] == "cleaned" for rec in ledger))
            first_cols = ledger[0]["columns"]
            self.assertTrue(first_cols["rna_seq"]["mapping"])
            self.assertEqual(first_cols["rna_seq"]["target_alphabet"],
                             list(summary["columns"]["rna_seq"]["alphabets"])[0])

            # 独立复核：回读原始输入，逐字符重算；应通过
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                vcode = validator.main([
                    os.path.join(out_dir, "cleaned.csv"),
                    "--raw-input", source])
            self.assertEqual(vcode, 0, buf.getvalue())
            self.assertIn("全部通过", buf.getvalue())

    def test_gap_drop_sync_and_mismatch_isolation(self):
        rows = [
            {"id": "ok", "rna_seq": "ACGU-ACGUA",
             "structure_mask": "((((.)))))"},
            {"id": "bad", "rna_seq": "ACGU-ACGUA",
             "structure_mask": "((((.))))"},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            source = os.path.join(tmp, "x.csv")
            self._write_csv(source, rows)
            out_dir = os.path.join(tmp, "out")
            summary = run(_parser().parse_args([
                source, "--seq-col", "rna_seq", "--align-col",
                "rna_seq=structure_mask", "--out", out_dir, "--gaps", "drop"]))
            self.assertEqual(summary["rows_cleaned"], 1)
            self.assertEqual(summary["rows_rejected"], 1)
            self.assertTrue(summary["align_check"]["passed"])

            with open(os.path.join(out_dir, "cleaned.csv"),
                      encoding="utf-8-sig", newline="") as src:
                got = list(csv.DictReader(src))
            self.assertEqual([g["id"] for g in got], ["ok"])
            self.assertEqual(got[0]["rna_seq"], "ACGUACGUA")
            self.assertEqual(got[0]["structure_mask"], "(((()))))")
            self.assertEqual(len(got[0]["rna_seq"]), len(got[0]["structure_mask"]))

            with open(os.path.join(out_dir, "rejected.csv"),
                      encoding="utf-8-sig", newline="") as src:
                rejected = list(csv.DictReader(src))
            self.assertEqual(len(rejected), 1)
            self.assertEqual(rejected[0]["id"], "bad")
            self.assertEqual(rejected[0]["_source_row_index"], "2")
            self.assertIn("原长不一致", rejected[0]["_rejection_reason"])

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                vcode = validator.main([
                    os.path.join(out_dir, "cleaned.csv"), "--raw-input", source])
            self.assertEqual(vcode, 0, buf.getvalue())
            self.assertIn("被隔离行复核", buf.getvalue())

    def test_validator_detects_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = os.path.join(tmp, "mini.csv")
            self._write_csv(source, self.sample, self.fields)
            out_dir = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main([
                    source, "--out", out_dir, "--align-col", "structure"]), 0)
            cleaned_path = os.path.join(out_dir, "cleaned.csv")

            # 1) 篡改成品：放入一个字母表外字符，独立复核必须失败
            with open(cleaned_path, encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh)
                rows = list(reader)
                fields = reader.fieldnames
            rows[0]["rna_seq"] = "X" + rows[0]["rna_seq"][1:]
            with open(cleaned_path, "w", encoding="utf-8-sig", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fields)
                writer.writeheader()
                writer.writerows(rows)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                bad_code = validator.main([cleaned_path, "--raw-input", source])
            self.assertEqual(bad_code, 1)
            self.assertIn("字母表外字符", buf.getvalue())

            # 2) 重建干净产物，篡改原始输入的一个碱基：回读重算必须发现不一致
            out_dir2 = os.path.join(tmp, "out2")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main([
                    source, "--out", out_dir2, "--align-col", "structure"]), 0)
            tampered_raw = os.path.join(tmp, "tampered_raw.csv")
            changed = [dict(r) for r in self.sample]
            changed[0]["rna_seq"] = "C" + changed[0]["rna_seq"][1:]
            self._write_csv(tampered_raw, changed, self.fields)
            buf2 = io.StringIO()
            with contextlib.redirect_stdout(buf2):
                bad_code2 = validator.main([
                    os.path.join(out_dir2, "cleaned.csv"),
                    "--raw-input", tampered_raw])
            self.assertEqual(bad_code2, 1)
            self.assertIn("与原始输入重算不一致(序列)", buf2.getvalue())

    def test_explicit_columns_and_failure_protection(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = os.path.join(tmp, "mini.csv")
            self._write_csv(source, self.sample, self.fields)

            explicit_dir = os.path.join(tmp, "explicit")
            with self.assertRaises(CurateInputError) as ctx:
                run(_parser().parse_args([
                    source, "--seq-col", "Sequence,dna_seq", "--out", explicit_dir]))
            self.assertIn("指定列不存在", str(ctx.exception))
            self.assertIn("Sequence", str(ctx.exception))
            self.assertFalse(os.path.exists(os.path.join(explicit_dir, "cleaned.csv")))

            single = run(_parser().parse_args([
                source, "--seq-col", "dna_seq", "--out", os.path.join(tmp, "single")]))
            self.assertEqual(single["sequence_columns"], ["dna_seq"])

            no_seq = os.path.join(tmp, "no_sequence.csv")
            self._write_csv(no_seq,
                            [{"id": r["id"], "note": r["note"]} for r in self.sample])
            failed_dir = os.path.join(tmp, "failed")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                failed_code = main([no_seq, "--out", failed_dir])
            self.assertEqual(failed_code, 2)
            self.assertIn("未能可靠识别", stdout.getvalue())
            self.assertFalse(os.path.exists(os.path.join(failed_dir, "cleaned.csv")))


if __name__ == "__main__":
    unittest.main()
