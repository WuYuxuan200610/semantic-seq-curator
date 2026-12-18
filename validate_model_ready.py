"""独立复核 curate.py 的产出。

故意不复用 curate.py 的任何代码：字母表、占位符与变换规则都在这里重新实现。
两步复核：

1. 只读成品（必需）：逐字符检查序列列是否全部落在目标字母表内；
   检查序列列与对齐注释列是否等长；用独立账本核对每行使用的字母表。
2. 回读原始输入（强烈建议，`--raw-input`）：从原始 CSV 的对应行独立重算
   每个清洗后的序列与对齐注释列，逐字符比对；并独立重算原长失配行，
   确认被隔离的 rejected 行确实原长不等、且没有混入模型表。

用法：
    python validate_model_ready.py cleaned_output/cleaned.csv \
        --raw-input examples/example_sequences.csv

退出码：0 = 全部通过；1 = 发现问题；2 = 参数/文件错误。
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import re
import sys

# 与 curate.py 中的字母表定义保持一致的独立副本（故意重复，避免共用实现）
PROFILES = {
    "dna": set("ACGTN"),
    "rna": set("ACGUN"),
    "nucleic-mixed": set("ACGTUN"),
    "dna-iupac": set("ACGTNRYWSKMBDHV"),
    "rna-iupac": set("ACGUNRYWSKMBDHV"),
    "protein": set("ACDEFGHIKLMNPQRSTVWYX"),
    "protein-extended": set("ACDEFGHIKLMNPQRSTVWYXBZJUO*"),
}
FORBIDDEN = set("-.*[]/\\ \t\r\n") | set("abcdefghijklmnopqrstuvwxyz")
PLACEHOLDER_RE = re.compile(r"\*\[ *(\d+)\]\*")
GAPS = set("-.")
AMBIG_SPECIAL = set("NRYWSKMBDHVX") | set("BJZX") | set("UO*")


def _fallback(alphabet):
    return "X" if alphabet in ("protein", "protein-extended") else "N"


def _expected_pair(raw_seq, raw_align, alphabet, placeholder_mode, gaps, unknown):
    """独立重算（序列, 对齐注释列）；规则与 curate 的对外语义一致但不共享代码。"""
    allowed = PROFILES[alphabet]
    fallback = _fallback(alphabet)
    out = []
    aout = [] if raw_align is not None else None
    i = 0
    while i < len(raw_seq):
        match = PLACEHOLDER_RE.match(raw_seq, i)
        if match:
            k = int(match.group(1))
            if placeholder_mode == "expand":
                out.append(fallback * k)
                if aout is not None:
                    span = raw_align[i:match.end()]
                    aout.append(span[0] * k if span and len(set(span)) == 1 else "." * k)
            else:
                out.append(match.group(0))
                if aout is not None:
                    aout.append(raw_align[i:match.end()])
            i = match.end()
            continue
        ch = raw_seq[i]
        upper = ch.upper()
        if upper in allowed:
            out.append(upper)
            if aout is not None:
                aout.append(raw_align[i])
        elif ch in GAPS:
            if gaps != "drop":
                out.append(fallback)
                if aout is not None:
                    aout.append(raw_align[i])
        elif upper in AMBIG_SPECIAL:
            if unknown != "drop":
                out.append(fallback)
                if aout is not None:
                    aout.append(raw_align[i])
        else:
            if unknown != "drop":
                out.append(fallback)
                if aout is not None:
                    aout.append(raw_align[i])
        i += 1
    return ("".join(out), ("".join(aout) if aout is not None else None))


def _read_csv(path):
    with open(path, encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle)
        return reader.fieldnames or [], list(reader)


def _read_json(path):
    with open(path, encoding="utf-8-sig") as handle:
        return json.load(handle)


def _read_ledger(path):
    records = []
    with open(path, encoding="utf-8-sig") as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError as exc:
                raise ValueError(f"账本第 {lineno} 行不是合法 JSON：{exc}") from exc
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description="独立复核模型就绪产物（并回读原始输入）")
    parser.add_argument("cleaned_csv", help="curate.py 生成的 cleaned.csv")
    parser.add_argument("--raw-input", default=None,
                        help="原始输入 CSV；提供后独立重算每个序列/对齐列并逐字符比对")
    parser.add_argument("--summary", default=None,
                        help="curation_summary.json（默认与 cleaned.csv 同目录）")
    parser.add_argument("--ledger", default=None,
                        help="curation_ledger.jsonl（默认与 cleaned.csv 同目录）")
    parser.add_argument("--rejected", default=None,
                        help="rejected.csv（默认与 cleaned.csv 同目录）")
    args = parser.parse_args(argv)

    out_dir = os.path.dirname(os.path.abspath(args.cleaned_csv))
    summary_path = args.summary or os.path.join(out_dir, "curation_summary.json")
    ledger_path = args.ledger or os.path.join(out_dir, "curation_ledger.jsonl")
    rejected_path = args.rejected or os.path.join(out_dir, "rejected.csv")
    try:
        summary = _read_json(summary_path)
        ledger = _read_ledger(ledger_path)
        cleaned_fields, cleaned_rows = _read_csv(args.cleaned_csv)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"[错误] 读取成品/摘要/账本失败：{exc}")
        return 2

    seq_cols = summary.get("sequence_columns") or []
    align_pairs = [(p["sequence_column"], p["align_column"])
                   for p in (summary.get("align_pairs") or [])]
    placeholder_mode = summary.get("placeholder_mode", "expand")
    gap_mode = summary.get("gap_mode", "substitute")
    unknown_mode = summary.get("unknown_mode", "substitute")
    clean_ledger = [r for r in ledger if r.get("status") == "cleaned"]
    rejected_ledger = [r for r in ledger if r.get("status") == "rejected"]

    problems = []
    if len(clean_ledger) != len(cleaned_rows):
        problems.append(
            f"账本 cleaned 记录数 {len(clean_ledger)} != 成品行数 {len(cleaned_rows)}")
    for col in seq_cols:
        if col not in cleaned_fields:
            problems.append(f"成品缺少序列列：{col}")
    for scol, acol in align_pairs:
        if acol not in cleaned_fields or scol not in cleaned_fields:
            problems.append(f"成品缺少对齐列：{scol}/{acol}")

    raw_rows = None
    raw_fields = []
    if args.raw_input:
        try:
            raw_fields, raw_rows = _read_csv(args.raw_input)
        except OSError as exc:
            print(f"[错误] 无法读取原始输入：{exc}")
            return 2
        for col in seq_cols + [a for _, a in align_pairs]:
            if col not in raw_fields:
                problems.append(f"原始输入缺少列：{col}")

    bad_char = bad_forbidden = checked_chars = align_len_bad = 0
    raw_seq_mismatch = raw_align_mismatch = 0
    hist = collections.Counter()
    checked_rows = 0
    raw_row_index_bad = 0

    for row_no, (row, rec) in enumerate(zip(cleaned_rows, clean_ledger), 1):
        checked_rows += 1
        row_columns = rec.get("columns") or {}
        raw_row = None
        if raw_rows is not None:
            row_index = rec.get("row_index")
            if not isinstance(row_index, int) or not (1 <= row_index <= len(raw_rows)):
                raw_row_index_bad += 1
            else:
                raw_row = raw_rows[row_index - 1]
        for col in seq_cols:
            value = row.get(col) or ""
            detail = row_columns.get(col) or {}
            alphabet = detail.get("target_alphabet") or ""
            allowed = PROFILES.get(alphabet)
            if value and allowed is None:
                problems.append(f"第 {row_no} 行 {col} 的字母表未知：{alphabet!r}")
                allowed = set()
            checked_chars += len(value)
            hist.update(value)
            bad_char += sum(1 for ch in value if ch not in (allowed or set()))
            bad_forbidden += sum(1 for ch in value if ch in FORBIDDEN)
            if raw_row is not None:
                raw_value = raw_row.get(col) or ""
                if raw_value:
                    expected, _ = _expected_pair(raw_value, None, alphabet,
                                                 placeholder_mode, gap_mode, unknown_mode)
                    if expected != value:
                        raw_seq_mismatch += 1
                elif value:
                    raw_seq_mismatch += 1
        for scol, acol in align_pairs:
            seq_value = row.get(scol) or ""
            align_value = row.get(acol) or ""
            if seq_value and align_value and len(seq_value) != len(align_value):
                align_len_bad += 1
            if raw_row is None:
                continue
            raw_seq = raw_row.get(scol) or ""
            raw_align = raw_row.get(acol) or ""
            alphabet = (row_columns.get(scol) or {}).get("target_alphabet") or ""
            if raw_seq and raw_align:
                if alphabet not in PROFILES:
                    continue
                _, expected_align = _expected_pair(
                    raw_seq, raw_align, alphabet, placeholder_mode, gap_mode, unknown_mode)
                if expected_align != align_value:
                    raw_align_mismatch += 1
            elif align_value:
                # 原始注释为空，清洗后也应为空（不允许凭空生成对齐列）
                raw_align_mismatch += 1

    # 原始输入覆盖率与失配行隔离复核
    rejected_verified = 0
    rejected_unmatched = 0
    raw_rows_covered = 0
    raw_rejected_expected = 0
    if raw_rows is not None:
        clean_indexes = {r.get("row_index") for r in clean_ledger}
        rejected_indexes = {r.get("row_index") for r in rejected_ledger}
        raw_rows_covered = len(clean_indexes | rejected_indexes)
        if len(clean_indexes) != len(clean_ledger) or len(rejected_indexes) != len(rejected_ledger):
            problems.append("账本中存在重复的 row_index")
        if raw_rows_covered != len(raw_rows):
            problems.append(f"账本未覆盖全部原始行：{raw_rows_covered}/{len(raw_rows)}")
        reject_csv = []
        if os.path.isfile(rejected_path):
            try:
                _, reject_csv = _read_csv(rejected_path)
            except OSError:
                reject_csv = []
        reject_map = {str(r.get("_source_row_index")): r for r in reject_csv}
        for rec in rejected_ledger:
            idx = rec.get("row_index")
            if not isinstance(idx, int) or not (1 <= idx <= len(raw_rows)):
                rejected_unmatched += 1
                continue
            raw_row = raw_rows[idx - 1]
            mismatches = []
            for scol, acol in align_pairs:
                s, a = raw_row.get(scol) or "", raw_row.get(acol) or ""
                if s and a and len(s) != len(a):
                    mismatches.append((scol, acol))
            if not mismatches:
                rejected_unmatched += 1
            else:
                raw_rejected_expected += 1
            written = reject_map.get(str(idx))
            if written is None or not (written.get("_rejection_reason") or ""):
                rejected_unmatched += 1
            else:
                rejected_verified += 1
        for scol, acol in align_pairs:
            for rec in clean_ledger:
                idx = rec.get("row_index")
                if isinstance(idx, int) and 1 <= idx <= len(raw_rows):
                    s, a = raw_rows[idx - 1].get(scol) or "", raw_rows[idx - 1].get(acol) or ""
                    if s and a and len(s) != len(a):
                        problems.append(
                            f"原长失配行（第 {idx} 行）未被隔离，仍出现在模型表中")
                        break
        summary_counts = (
            ("rows", len(raw_rows)),
            ("rows_cleaned", len(clean_ledger)),
            ("rows_rejected", len(rejected_ledger)),
        )
        for key, actual in summary_counts:
            if summary.get(key) != actual:
                problems.append(f"摘要 {key}={summary.get(key)!r} 与实际 {actual} 不一致")

    ok = (bad_char == 0 and bad_forbidden == 0 and align_len_bad == 0
          and raw_seq_mismatch == 0 and raw_align_mismatch == 0
          and raw_row_index_bad == 0
          and rejected_unmatched == 0 and not problems)
    print("=" * 74)
    print("独立复核：模型就绪产物")
    print("=" * 74)
    print(f"成品                      : {args.cleaned_csv}")
    print(f"行数                      : {checked_rows:,}")
    print(f"序列列                    : {seq_cols}")
    print(f"检查字符数                : {checked_chars:,}")
    print(f"字母表外字符              : {bad_char}   (必须为 0)")
    print(f"禁用字符命中              : {bad_forbidden}   (必须为 0)")
    print(f"实际出现的字符全集        : {''.join(sorted(hist))}")
    print(f"对齐列长度不符            : {align_len_bad}   (必须为 0)")
    if raw_rows is not None:
        print(f"原始输入行数              : {len(raw_rows):,}")
        print(f"账本覆盖原始行            : {raw_rows_covered:,}")
        print(f"与原始输入重算不一致(序列): {raw_seq_mismatch}")
        print(f"与原始输入重算不一致(注释): {raw_align_mismatch}")
        print(f"被隔离行复核(原长确实不等): {raw_rejected_expected:,}")
        print(f"拒绝清单核对              : {rejected_verified:,}/{len(rejected_ledger)}")
    else:
        print("提示: 未提供 --raw-input，本次只做成品侧检查，"
              "未验证与原始输入的变换一致性。")
    if problems:
        for item in problems:
            print(f"[问题] {item}")
    print()
    print("结论:", "全部通过，输出可直接进模型输入口" if ok else "存在问题")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
