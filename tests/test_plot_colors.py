import unittest

import numpy as np
from matplotlib import colormaps

from unidec import tools
from unidec.modules.plotting import color_utils


class TestPlotColors(unittest.TestCase):
    def test_legacy_research_script_imports_resolve_to_shared_helpers(self):
        self.assertIs(tools.get_luminance, color_utils.get_luminance)
        self.assertIs(tools.make_alpha_cmap, color_utils.make_alpha_cmap)

    def test_luminance_accepts_rgb_sequences_and_color_objects(self):
        class RedColor:
            def Red(self):
                return 100

            def Green(self):
                return 0

            def Blue(self):
                return 0

        for color in ((100, 0, 0), RedColor()):
            for formula, expected in enumerate((21.26, 29.9, np.sqrt(2990))):
                with self.subTest(color=color, formula=formula):
                    self.assertAlmostEqual(color_utils.get_luminance(color, type=formula), expected)

    def test_color_index_wraps_for_each_palette(self):
        self.assertEqual(color_utils.get_color_from_index(11), "purple")
        self.assertEqual(color_utils.get_color_from_index(-1), "magenta")
        self.assertEqual(color_utils.get_color_from_index(10, "tab"), "tab:blue")
        self.assertEqual(color_utils.get_color_from_index(8, "Set2"), colormaps["Set2"].colors[0])

    def test_alpha_colormap_preserves_rgb_and_varies_opacity(self):
        cmap = color_utils.make_alpha_cmap((0.2, 0.4, 0.6), 0.75)
        np.testing.assert_allclose(cmap(0.0), [0.2, 0.4, 0.6, 0.0])
        np.testing.assert_allclose(cmap(1.0), [0.2, 0.4, 0.6, 0.75])
        self.assertAlmostEqual(cmap(0.5)[3], 0.375, places=2)

    def test_color_map_array_normalizes_values_and_aligns_alpha_maps(self):
        palette = colormaps["viridis"]
        maps, rgb = color_utils.color_map_array([30, 10, 20], palette, 0.6)
        np.testing.assert_allclose(rgb, palette([1.0, 0.0, 0.5])[:, :3])
        np.testing.assert_allclose([cmap(0.0) for cmap in maps], np.column_stack((rgb, [0, 0, 0])))
        np.testing.assert_allclose([cmap(1.0) for cmap in maps], np.column_stack((rgb, [0.6, 0.6, 0.6])))
