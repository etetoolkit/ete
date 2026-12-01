import unittest

from ete4.utils import SVG_COLORS


class TestSvgColors(unittest.TestCase):
    def test_lightseagreen_and_darkcyan(self):
        self.assertIn("lightseagreen", SVG_COLORS)
        self.assertIn("darkcyan", SVG_COLORS)
        self.assertNotIn("lightseagreendarkcyan", SVG_COLORS)


if __name__ == '__main__':
    unittest.main()
