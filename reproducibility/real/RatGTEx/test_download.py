"""Test downloader provenance and resume checks with mocked curl, no network."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import download_server as download


class DownloadTests(unittest.TestCase):
    def test_download_then_verified_skip_then_corruption(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp) / "raw"

            def fake_curl(args, check):
                dest = Path(args[args.index("--output") + 1])
                # Deliberately synthetic bytes, never fetched from the network.
                dest.write_bytes(b"\x1f\x8bsynthetic" if ".gz.part" in str(dest) else b"synthetic metadata\n")

            with patch.object(sys, "argv", ["download_server.py", "--root", str(root)]), \
                 patch.object(download.shutil, "which", return_value="mock_curl"), \
                 patch.object(download.subprocess, "run", side_effect=fake_curl) as calls:
                download.main()
                self.assertEqual(calls.call_count, 7)
                m = json.loads((root / "download_manifest.json").read_text())
                self.assertEqual(len(m["files"]), 7)
                download.main()
                self.assertEqual(calls.call_count, 7)
                (root / "rat_ids.txt").write_text("tampered")
                with self.assertRaises(RuntimeError):
                    download.main()


if __name__ == "__main__":
    unittest.main()
