"""Small regression checks for the verification drivers."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import verify_broadcast as broadcast
import verify_ilp_certs as ilp
import verify_all as batch

ROOT = Path(__file__).resolve().parents[1]

class VerificationTests(unittest.TestCase):
    def test_schedule_certificate(self):
        data = json.loads((ROOT / "cert_23_33.json").read_text())
        self.assertEqual(broadcast.verify(data), (23, 33, 5))
        invalid = copy.deepcopy(data)
        invalid["schedules"]["0"][0].append(invalid["schedules"]["0"][0][0])
        with self.assertRaises(ValueError):
            broadcast.verify(invalid)
        invalid = copy.deepcopy(data)
        del invalid["schedules"]["0"]
        with self.assertRaises(ValueError):
            broadcast.verify(invalid)

    def test_missing_exact_certs_fails(self):
        with tempfile.TemporaryDirectory() as d, patch.object(ilp, "DATA", Path(d)), patch("sys.argv", ["verify_ilp_certs.py"]):
            self.assertEqual(ilp.main(), 1)

    def test_job_coverage_counts(self):
        self.assertEqual(len(batch.published_graph_jobs()), 593)
        self.assertEqual(len(batch.published_p25_jobs()), 198)

    def test_invalid_cube_coverage_fails(self):
        source = ROOT / "certs/job14_cubejobs.txt"
        jobs = batch.read_jobs(source)
        base = batch.key(jobs[0])
        jobs[-1]["clauses_neg_cubes"].pop()
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "jobs.txt"
            path.write_text("\n".join(map(json.dumps, jobs)))
            with self.assertRaises(ValueError):
                batch.check_cube_file(path, base, 64)

if __name__ == "__main__":
    unittest.main()
