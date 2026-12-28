"""Check links using only files delivered in the source snapshot."""
from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]
ONLINE = "https://github.com/dgoldman0/genetic-network-discovery/blob/main/"


class Guides(unittest.TestCase):
    def test_guide_targets_and_headings(self):
        homes = [ROOT/"README.md", ROOT/"adaptive_kinship/README.md", ROOT/"genetic_kinship/README.md"]
        pages = [*ROOT.glob("*.md"), *homes[1:], ROOT/"genetic_kinship/RECONSTRUCTION.md",
                 *(ROOT/"tools").glob("*.md"), *(ROOT/"tools/experimental").glob("*.md"),
                 *(ROOT/"applications").rglob("*.md")]
        for page in pages:
            for url in re.findall(r"\]\(([^)]+)\)", page.read_text(encoding="utf8")):
                with self.subTest(page=page.name, url=url):
                    path, _, fragment = url.partition("#")
                    if page in homes:
                        # Wheel descriptions and individual sdists lack the full source tree.
                        self.assertTrue(path.startswith("https://"))
                    if path.startswith(ONLINE):
                        target = ROOT/path.removeprefix(ONLINE)
                    elif "://" in path:
                        continue
                    else:
                        target = page.parent/path if path else page
                    self.assertTrue(target.is_relative_to(ROOT))
                    self.assertTrue(target.exists(), str(target))
                    if fragment:
                        text = target.read_text(encoding="utf8")
                        titles = re.findall(r"^#+ (.*)", text, re.MULTILINE)
                        anchors = [re.sub(r"[^\w -]", "", s.lower()).replace(" ", "-") for s in titles]
                        self.assertIn(fragment, anchors)
