"""发现循环回归测试（标准 unittest）：观察 → LLM 提假设 → 代码验证 → 裁定。

全部离线运行，不连任何模型。运行：
    python -m unittest discover -s . -p "test_*.py"
或：python test_discover.py
"""
import contextlib
import csv
import io
import json
import os
import tempfile
import unittest

from discover_conventions import (
    DOCUMENTED_SOURCES,
    MIN_SAMPLES,
    SUPPORTED_PREDICTIONS,
    VERDICT_MEANING,
    evaluate_predictions,
    external_verdict,
    main,
    observe,
    parse_claim,
    parse_hypotheses,
    probe_anchor_span,
    verdict,
)

HERE = os.path.dirname(os.path.abspath(__file__))
DEMO = os.path.join(HERE, "examples", "convention_discovery_demo.csv")
ANCHOR = os.path.join(HERE, "examples", "placeholder_anchor_demo.csv")


def table_part(out):
    """只取裁定表格的表格体（两条长分隔线之间）。

    不能用“图例文字”来切分：等级说明里本来就写着 CONFIRMED 等字样，
    切不干净会把图例当成表格行，导致断言失真。
    """
    lines = out.splitlines()
    dashes = [i for i, line in enumerate(lines)
              if line.strip() and set(line.strip()) == {"-"} and len(line.strip()) > 20]
    if len(dashes) >= 2:
        return "\n".join(lines[dashes[0] + 1:dashes[1]])
    return out


class DiscoverTests(unittest.TestCase):
    def run_cli(self, argv):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            code = main(argv)
        return code, buf.getvalue()

    def test_supported_predictions_and_parse_discipline(self):
        self.assertIn("span_equals_number_in_token", SUPPORTED_PREDICTIONS)
        self.assertIn("span_equals_token_width", SUPPORTED_PREDICTIONS)

        ok, err = parse_hypotheses(json.dumps([
            {"pattern": "star_bracket_number", "hypothesis": "计数",
             "prediction": "span_equals_number_in_token"}]))
        self.assertEqual(len(ok), 1)
        self.assertFalse(err)
        self.assertEqual(ok[0]["prediction"], "span_equals_number_in_token")

        bad, _ = parse_hypotheses(json.dumps([
            {"pattern": "star_bracket_number", "hypothesis": "计数",
             "prediction": "我用眼睛看出来的"}]))
        self.assertEqual(len(bad), 1)
        self.assertEqual(bad[0]["prediction"], "")
        self.assertIn("不受支持", bad[0]["rationale"])

        not_json, err3 = parse_hypotheses("我觉得是计数")
        self.assertEqual(not_json, [])
        self.assertIn("不是合法 JSON", err3)

    def test_verdict_thresholds(self):
        self.assertEqual(verdict(1.0, MIN_SAMPLES - 1), "UNTESTABLE")
        self.assertEqual(verdict(1.0, 1000), "CONFIRMED")
        self.assertEqual(verdict(0.0, 1000), "REFUTED")
        self.assertEqual(verdict(None, 1000), "UNTESTABLE")

    def test_observe_and_short_flank(self):
        profile = observe(DEMO, "seq_with_markers", 1000)
        suspects = {s["pattern"]: s for s in
                    profile["seq_with_markers"]["suspects"]}
        self.assertIn("star_bracket_number", suspects)
        self.assertGreater(suspects["star_bracket_number"]["count"], 0)
        self.assertIn("lowercase_letters", suspects)
        self.assertGreater(suspects["lowercase_letters"]["count"], 0)

        probe = probe_anchor_span(
            DEMO, "seq_with_markers", "reference_sequence",
            suspects["lowercase_letters"]["regex"], 15, 500)
        self.assertGreater(probe["tested"], 0)

        # 记号靠近序列开头，左侧只剩 3 个字母：必须仍能锚定
        seq = "ACG*[2]*" + "TTTGGGCCCAAATTTGGGCCC"
        ref = "ACG" + "GT" + "TTTGGGCCCAAATTTGGGCCC"
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "short_prefix.csv")
            with open(path, "w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=["id", "seq", "ref"])
                writer.writeheader()
                writer.writerow({"id": "s1", "seq": seq, "ref": ref})
            result = probe_anchor_span(
                path, "seq", "ref", r"\*\[ *(\d+)\]\*", 15, 100)
            self.assertEqual(result["tested"], 1)
            self.assertEqual(result["spans"], [2])

    def test_observe_angle_and_tilde_question_patterns(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "tokens.csv")
            with open(path, "w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=["seq"])
                writer.writeheader()
                writer.writerow({"seq": "ACGU<m6A>ACGU~?~ACGU"})
            profile = observe(path, "seq", 100)
            suspects = {s["pattern"] for s in profile["seq"]["suspects"]}
            self.assertIn("angle_modification_tag", suspects)
            self.assertIn("tilde_question_tag", suspects)

    def test_rna_reference_conversion(self):
        left = "ACGUGCAUCCGAAUGCGUG"
        right = "UGCAUCGGAAUCCGUAUGCG"
        rows = []
        for i in range(30):
            rows.append({"id": f"r{i}", "seq": left + "*[3]*" + right,
                         "ref": left + "UUU" + right})
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "rna_ref.csv")
            with open(path, "w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=["id", "seq", "ref"])
                writer.writeheader()
                writer.writerows(rows)
            result = probe_anchor_span(
                path, "seq", "ref", r"\*\[ *(\d+)\]\*", 15, 100)
            self.assertEqual(result["tested"], 30)
            self.assertTrue(all(span == 3 for span in result["spans"]))

    def test_end_to_end_demo(self):
        code, out = self.run_cli([
            DEMO, "--seq-col", "seq_with_markers",
            "--ref-col", "reference_sequence", "--llm", "mock"])
        self.assertEqual(code, 0)
        body = table_part(out)
        self.assertIn("CONFIRMED", body)
        self.assertTrue("WEAK" in body or "REFUTED" in body)
        self.assertIn("lowercase_letters", out)
        self.assertNotIn("0        —", out)

        code2, out2 = self.run_cli([
            DEMO, "--seq-col", "seq_with_markers", "--llm", "mock"])
        body2 = table_part(out2)
        self.assertEqual(code2, 0)
        self.assertIn("UNTESTABLE", body2)
        for word in ("CONFIRMED", "REFUTED", "DOCUMENTED"):
            self.assertNotIn(word, body2)

        code3, out3 = self.run_cli([
            ANCHOR, "--seq-col", "seq_with_placeholder",
            "--ref-col", "reference_sequence", "--llm", "mock"])
        body3 = table_part(out3)
        self.assertEqual(code3, 0)
        self.assertIn("UNTESTABLE", body3)
        self.assertNotIn("CONFIRMED", body3)

    def test_external_evidence_anti_hallucination(self):
        hits = [
            {"title": "工具文档", "url": "https://real.example/docs#marker",
             "snippet": "标记 *[k]* 表示该位置原有 k 个残基未能确定，已折叠为记号。"},
            {"title": "论坛贴", "url": "https://real.example/forum/1",
             "snippet": "这个记号在不同流程里含义不一致，请以工具文档为准。"},
        ]
        ghost = json.dumps({
            "claim": "它是计数", "source_url": "https://made-up.example/x",
            "supporting_snippet": "标记 *[k]* 表示该位置原有 k 个残基未能确定，已折叠为记号。",
            "source_type": "official_docs"}, ensure_ascii=False)
        claim, why = parse_claim(ghost, hits)
        self.assertIsNone(claim)
        self.assertIn("不存在", why)

        mismatch = json.dumps({
            "claim": "它是计数",
            "source_url": "https://real.example/docs#marker",
            "supporting_snippet": "文档里根本没写这句话。",
            "source_type": "official_docs"}, ensure_ascii=False)
        claim2, why2 = parse_claim(mismatch, hits)
        self.assertIsNone(claim2)
        self.assertIn("不符", why2)

        good = json.dumps({
            "claim": "k 是被折叠的残基数",
            "source_url": "https://real.example/docs#marker",
            "supporting_snippet": "标记 *[k]* 表示该位置原有 k 个残基未能确定，已折叠为记号。",
            "source_type": "official_docs"}, ensure_ascii=False)
        claim3, why3 = parse_claim(good, hits)
        self.assertIsNotNone(claim3)
        self.assertFalse(why3)
        self.assertEqual(external_verdict(claim3), "DOCUMENTED")

        forum = dict(claim3, source_type="forum")
        self.assertEqual(external_verdict(forum), "UNVERIFIED_HYPOTHESIS")
        self.assertEqual(external_verdict(None), "UNTESTABLE")
        self.assertIn("DOCUMENTED", VERDICT_MEANING)
        self.assertIn("CONFIRMED", VERDICT_MEANING)
        self.assertIn("official_docs", DOCUMENTED_SOURCES)

    def test_mock_search_mode(self):
        code4, out4 = self.run_cli([
            DEMO, "--seq-col", "seq_with_markers", "--llm", "mock",
            "--search", "mock"])
        body4 = table_part(out4)
        self.assertEqual(code4, 0)
        self.assertIn("DOCUMENTED", body4)
        self.assertIn("UNTESTABLE", body4)
        self.assertNotIn("real", out4)
        self.assertIn("example.invalid", out4)
        self.assertIn("残基未能确定", out4)

    def test_two_phase_agent_exchange(self):
        with tempfile.TemporaryDirectory() as tmp:
            qfile = os.path.join(tmp, "queries.json")
            efile = os.path.join(tmp, "evidence.json")

            code5, _ = self.run_cli([
                DEMO, "--seq-col", "seq_with_markers", "--llm", "mock",
                "--emit-queries", qfile])
            self.assertEqual(code5, 0)
            self.assertTrue(os.path.isfile(qfile))
            with open(qfile, encoding="utf-8-sig") as fh:
                manifest = json.load(fh)
            self.assertTrue(manifest["unresolved"])
            self.assertTrue(manifest["unresolved"][0]["suggested_queries"])
            self.assertIn("code_search",
                          manifest["unresolved"][0]["suggested_queries"])
            self.assertIn("search_strategy", manifest)
            self.assertTrue(manifest["search_strategy"]["first_choice"]
                            .startswith("代码搜索"))
            self.assertIn("DOCUMENTED", manifest["evidence_quality_rules"])
            self.assertIn("response_schema", manifest)
            self.assertTrue(any("联网" in s for s in manifest["instructions"]))

            evidence = {
                "star_bracket_number": {
                    "search_queries": ["marker notation"],
                    "hits": [{"title": "工具文档",
                              "url": "https://real.example/docs#m",
                              "snippet": "标记 *[k]* 表示该位置原有 k 个残基未能确定，已折叠。"}],
                    "claim": {"text": "k 是被折叠的残基数",
                              "source_url": "https://real.example/docs#m",
                              "supporting_snippet":
                                  "标记 *[k]* 表示该位置原有 k 个残基未能确定，已折叠。",
                              "source_type": "official_docs"},
                },
                "lowercase_letters": {
                    "search_queries": ["lowercase"],
                    "hits": [{"title": "无关页",
                              "url": "https://real.example/other",
                              "snippet": "与本记号无关的内容。"}],
                    "claim": {"text": "小写代表低置信度",
                              "source_url": "https://real.example/other",
                              "supporting_snippet": "小写代表低置信度",
                              "source_type": "official_docs"},
                },
            }
            with open(efile, "w", encoding="utf-8-sig") as fh:
                json.dump(evidence, fh, ensure_ascii=False)

            code6, out6 = self.run_cli([
                DEMO, "--seq-col", "seq_with_markers", "--llm", "mock",
                "--evidence", efile])
            body6 = table_part(out6)
            self.assertEqual(code6, 0)
            self.assertNotIn("无法读取", out6)
            self.assertIn("DOCUMENTED", body6)
            self.assertGreaterEqual(body6.count("UNTESTABLE"), 1)
            self.assertIn("real.example/docs#m", out6)

            code7, _ = self.run_cli([
                DEMO, "--seq-col", "seq_with_markers", "--llm", "mock",
                "--emit-queries", qfile, "--evidence", efile])
            self.assertEqual(code7, 2)


if __name__ == "__main__":
    unittest.main()
