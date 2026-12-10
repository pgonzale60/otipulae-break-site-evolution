"""Tests for GRS gene families and polished annotation orthogroups."""

import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES_DIR = ROOT / "results/UNFROZEN/gene_family_context/grs_gene_families"


class TestGrsGeneFamilies(unittest.TestCase):
    def setUp(self):
        self.per_gene_path = TABLES_DIR / "grs_97_gene_models.tsv"
        self.family_path = TABLES_DIR / "grs_family_summary.tsv"
        self.assertTrue(
            self.per_gene_path.is_file(), f"Missing {self.per_gene_path}"
        )
        self.assertTrue(self.family_path.is_file(), f"Missing {self.family_path}")

    def test_per_gene_table_completeness(self):
        with open(self.per_gene_path, newline="", encoding="utf-8") as f:
            reader = list(csv.DictReader(f, delimiter="\t"))

        self.assertEqual(len(reader), 97, "Expected exactly 97 GRS genes")

        # Check required columns
        req_cols = [
            "gene",
            "transcript_id",
            "end",
            "strand",
            "orientation",
            "orthogroup",
            "old_orthogroup",
            "og_size_cew1",
            "og_n_species",
            "c_elegans_present",
            "og_members_cew1_grs",
            "pfam_domains",
            "interpro_domains",
            "te_derived_domain",
            "evidence_level",
            "te_tier",
            "old_te_tier",
            "te_cds_overlap_pct",
            "gene_len",
            "anti_22G_mapq30",
            "sense_22G_mapq30",
            "anti_22G_rpk",
            "overall_max_tpm",
        ]
        for col in req_cols:
            self.assertIn(col, reader[0], f"Missing column {col}")

        # Check orientation values
        orientations = [r["orientation"] for r in reader]
        self.assertEqual(
            sum(1 for o in orientations if o == "outward"),
            73,
            "Expected 73/97 outward genes",
        )

        # Check evidence levels
        ev_levels = [r["evidence_level"] for r in reader]
        self.assertEqual(
            sum(1 for e in ev_levels if e == "transcript_supported"),
            36,
            "Expected 36 transcript-supported genes",
        )
        self.assertEqual(
            sum(1 for e in ev_levels if e == "homology_only"),
            61,
            "Expected 61 homology-only genes",
        )

    def test_family_summary_table(self):
        with open(self.family_path, newline="", encoding="utf-8") as f:
            families = {r["orthogroup"]: r for r in csv.DictReader(f, delimiter="\t")}

        # Main family
        self.assertIn("OG0001161", families)
        og1161 = families["OG0001161"]
        self.assertEqual(int(og1161["grs_genes"]), 19)
        self.assertEqual(int(og1161["cew1_total"]), 21)
        self.assertEqual(int(og1161["n_species"]), 11)
        self.assertEqual(og1161["c_elegans_present"], "n")
        self.assertEqual(float(og1161["frac_outward"]), 1.0)
        self.assertEqual(og1161["old_og_replaces"], "OG0000641")

        # Helitron/PIF1 family
        self.assertIn("OG0000081", families)
        og81 = families["OG0000081"]
        self.assertEqual(int(og81["grs_genes"]), 12)
        self.assertEqual(int(og81["cew1_total"]), 16)
        self.assertEqual(int(og81["n_species"]), 21)
        self.assertEqual(float(og81["frac_outward"]), 1.0)

        # O. tipulae specific family
        self.assertIn("OG0014255", families)
        og14255 = families["OG0014255"]
        self.assertEqual(int(og14255["grs_genes"]), 6)
        self.assertEqual(int(og14255["n_species"]), 1)
        self.assertEqual(og14255["old_og_replaces"], "OG0012909")

        # SET domain family
        self.assertIn("OG0004041", families)
        og4041 = families["OG0004041"]
        self.assertEqual(int(og4041["grs_genes"]), 3)
        self.assertEqual(og4041["old_og_replaces"], "OG0003978")


if __name__ == "__main__":
    unittest.main()
