"""Negative tests on in-memory inputs, with no edits to the manuscripts."""
from graphlib import CycleError
import json
import unittest
from unittest.mock import patch

import registry


class RegistryTests(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(registry.read("references/claims.json"))
        self.original = registry.read

    def validate(self):
        def read(path):
            if str(path) == "references/claims.json":
                return json.dumps(self.data)
            return self.original(path)
        with patch.object(registry, "read", read):
            registry.validate()

    def test_unknown_input(self):
        self.data["01-factor-optimization"]["claims"][0]["depends"] = ["UNKNOWN"]
        with self.assertRaisesRegex(ValueError, "Unknown prerequisite"):
            self.validate()

    def test_cycle(self):
        self.data["01-factor-optimization"]["claims"][0]["depends"] = ["FO-T01"]
        with self.assertRaises(CycleError):
            self.validate()

    def test_statement_change(self):
        self.data["03-individual-coefficients"]["claims"][0]["statement_sha256"] = "0"*64
        with self.assertRaisesRegex(ValueError, "Statement changes.*IC-T01.*IC-C01"):
            self.validate()

    def test_impact(self):
        graph = {"A": [], "B": ["A"], "C": ["B"], "D": []}
        self.assertEqual(registry.downstream(graph, ["A"]), ["A", "B", "C"])


if __name__ == "__main__":
    unittest.main()
