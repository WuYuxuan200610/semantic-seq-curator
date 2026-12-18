"""边界用例与 Agent 架构回归测试（标准 unittest）。

运行：python -m unittest discover -s . -p "test_*.py"
或：  python test_agent.py
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from semantic_seq_curator.agent import (
    SemanticSeqCuratorAgent, LLMReasoner, SEMANTIC_CLASSES,
)
from semantic_seq_curator.tools import TOOL_REGISTRY


class AgentTests(unittest.TestCase):
    def test_tool_registry(self):
        self.assertEqual(len(TOOL_REGISTRY), 5)
        self.assertTrue(all(
            getattr(t, "name", None) and getattr(t, "description", None)
            and hasattr(t, "run") for t in TOOL_REGISTRY.values()))

    def test_semantic_classes_closed(self):
        self.assertEqual(
            set(SEMANTIC_CLASSES),
            {"sequencing_error", "iupac_ambiguity",
             "functional_modification", "unknown_artifact"})

    def test_gap_and_case(self):
        agent = SemanticSeqCuratorAgent("nucleic_lm_pretraining", "dna")
        r = agent.curate("g1", "ACGT-ACGT")[0]
        self.assertEqual(r.semantic_class, "functional_modification")
        self.assertTrue(r.action.startswith("keep"))

        r = agent.curate("g2", "acgtracgt")[0]
        self.assertEqual(r.semantic_class, "iupac_ambiguity")
        self.assertEqual(r.original_char, "R")

    def test_auto_rna_and_protein_asn(self):
        b = SemanticSeqCuratorAgent("nucleic_lm_pretraining", "auto")
        r = b.curate("g3", "ACGUNACGU")[0]
        self.assertEqual(r.semantic_class, "iupac_ambiguity")

        c = SemanticSeqCuratorAgent("protein_lm_pretraining", "protein")
        # 蛋白 N = 天冬酰胺（标准，不触发）
        self.assertEqual(len(c.curate("g4", "MKNAL")), 0)

    def test_unknown_task_raises(self):
        with self.assertRaises(ValueError):
            SemanticSeqCuratorAgent("no_such_task")

    def test_llm_reasoner_valid_and_fallback(self):
        mock = lambda p: json.dumps({
            "semantic_class": "iupac_ambiguity",
            "action": "keep_annotate_uncertainty",
            "confidence": 0.8, "reason": "IUPAC 模糊码", "downstream_label": {}})
        llm_agent = SemanticSeqCuratorAgent(
            "nucleic_lm_pretraining", "dna", reasoner=LLMReasoner(mock))
        r = llm_agent.curate("g5", "ACGTR")[0]
        self.assertEqual(r.semantic_class, "iupac_ambiguity")

        bad = lambda p: "这不是 JSON"
        llm_agent2 = SemanticSeqCuratorAgent(
            "nucleic_lm_pretraining", "dna", reasoner=LLMReasoner(bad))
        r = llm_agent2.curate("g6", "ACGTR")[0]
        self.assertEqual(r.semantic_class, "unknown_artifact")
        self.assertEqual(r.action, "flag_human_review")

    def test_react_trace_and_placeholder(self):
        agent = SemanticSeqCuratorAgent("nucleic_lm_pretraining", "dna")
        r = agent.curate("g7", "ACGTNACGT")[0]
        steps = [t["step"] for t in r.trace]
        self.assertIn("thought", steps)
        self.assertIn("action", steps)
        self.assertIn("observation", steps)

        ph = agent.curate("g8", "ACG*[19]*ACGT")
        self.assertEqual(len(ph), 1)
        self.assertEqual(ph[0].original_char, "*[19]*")
        self.assertEqual(ph[0].action, "expand_to_n")
        self.assertEqual(ph[0].downstream_label.get("restored_bases"), 19)
        self.assertEqual(ph[0].semantic_class, "unknown_artifact")
        self.assertIn("FASTA", ph[0].reason)
        self.assertIn("2168", ph[0].reason)


if __name__ == "__main__":
    unittest.main()
