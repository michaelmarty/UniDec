import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import numpy as np
from matplotlib.figure import Figure
from numpy.testing import assert_allclose, assert_array_equal

from unidec.modules import UniFit


class TestUniFit(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.header = str(Path(directory.name) / "binding")
        self.axes = Figure().subplots()
        self.graph_axes = Figure().subplots()
        self.histogram = Mock()
        self.protein = np.ones(5)
        self.ligand = np.array([0., 0.5, 1., 2., 4.])
        # With one binding site, total concentrations give a quadratic for [PL].
        kd = 2.
        total = self.protein + self.ligand + kd
        bound = 2 * self.protein * self.ligand / (total + np.sqrt(total**2 - 4 * self.protein * self.ligand))
        self.data = np.array([1 - bound, bound])

    def fit(self, **kwargs):
        options = dict(header=self.header, plot1=self.axes, plot2=self.graph_axes, plot3=self.histogram,
                       bootnum=0, label="Ligand (µM)")
        options.update(kwargs)
        return UniFit.KDmodel(self.data, self.protein, self.ligand, **options)

    def topology(self, protein=3, ligand=4, **kwargs):
        # Inspect the actual setup through the constructor without optimizing KDs.
        with patch.object(UniFit.KDmodel, "RunKDFit", autospec=True,
                          side_effect=lambda model, **opts: model.SetupModelAgg(**opts)
                          if model.ligaggmode else model.SetupModel(**opts)):
            return self.fit(numtotprot=protein, numtotlig=ligand, **kwargs)

    def test_single_site_recovers_kd_mass_balance_and_outputs(self):
        model = self.fit()
        self.assertEqual(model.Return()[1], 1)
        self.assertLess(model.error, 1e-16)
        assert_allclose(model.fit[0], [2.], atol=1e-7)
        assert_allclose(model.fitgrid, self.data, atol=1e-8)
        assert_allclose(model.kdargs.pfrees, self.data[0], atol=1e-8)
        assert_allclose(model.kdargs.lfrees, self.ligand - self.data[1], atol=1e-8)
        assert_allclose(np.loadtxt(self.header + "_kds.txt"), 2.)
        self.assertIsNone(model.stddevs)
        self.assertEqual(self.axes.get_xlabel(), "Ligand (µM)")
        self.assertEqual([line.get_label() for line in self.axes.lines[::2]], ["P1L0", "P1L1"])
        assert_allclose(self.axes.lines[1].get_ydata(), self.data[0], atol=1e-8)
        self.assertTrue(any(text.get_text() == "KD0=2 Ligand (µM)" for text in self.graph_axes.texts))
        self.histogram.histogram.assert_not_called()

    def test_automatic_model_selection(self):
        model = self.fit(lig="test", prot="test")
        self.assertEqual(model.protmodel, "free")
        self.assertIn(model.ligmodel, ("free", "one"))
        assert_allclose(model.fit[0], [2.], atol=1e-7)

    def test_model_comparison_decisions(self):
        cases = [
            (4., 2., 3, 2, 10, 1), (2., 4., 2, 3, 10, 0),
            (40., 1., 1, 2, 10, 1), (1., 40., 2, 1, 10, 0),
            (1.01, 1., 1, 2, 10, 0), (1., 1.01, 2, 1, 10, 1),
            (2., 2., 3, 2, 10, 1), (2., 2., 2, 3, 10, 0),
            (2., 2., 2, 2, 10, 0), (2., 2., 12, 2, 10, 1),
        ]
        for e1, e2, p1, p2, n, expected in cases:
            with self.subTest(e1=e1, e2=e2, p1=p1, p2=p2, n=n):
                probability, model = UniFit.CompareModels(e1, e2, p1, p2, n, 0.95)
                self.assertEqual(model, expected)
                self.assertGreaterEqual(probability, 0)
                self.assertLessEqual(probability, 1)
        self.assertEqual(UniFit.Ftest(2., 2., 2, 2, 10), 0)
        self.assertAlmostEqual(UniFit.Ftest(4., 2., 2, 2, 10), UniFit.Ftest(2., 4., 2, 2, 10))
        with self.assertRaises(SystemExit):
            UniFit.Ftest(4., 2., 3, 2, 10)

    def test_model_search_uses_fixed_candidates_and_selects_lower_error(self):
        cases = [(3, 4, None, "series", 4), (1, 4, "free", None, 2), (3, 0, None, None, 2)]
        for protein, ligand, fixed_protein, fixed_ligand, count in cases:
            with self.subTest(protein=protein, ligand=ligand):
                model = self.topology(protein, ligand)
                with patch.object(model, "RunKDFit", side_effect=[[10 - i, 1] for i in range(count)]) as run:
                    best = model.FindBestModel(fixed_protein, fixed_ligand)
                self.assertEqual(run.call_count, count)
                self.assertEqual(best.tolist(), [run.call_args.kwargs["prot"], run.call_args.kwargs["lig"]])

        model = self.topology(protein=1)
        with patch.object(model, "RunKDFit", side_effect=[[1.01, 1], [1., 2]]):
            assert_array_equal(model.FindBestModel(None, None), ["free", "free"])

    def test_protein_and_ligand_modes_tie_the_expected_reactions(self):
        for mode, protein_groups, ligand_groups in [
            ("free", 2, 12), ("one", 1, 1), ("series", 5, 3), ("parallel", 2, 4)
        ]:
            with self.subTest(mode=mode):
                protein = self.topology(prot=mode, lig="free")
                ligand = self.topology(prot="free", lig=mode)
                for model, reagent, expected in [(protein, [1, 0], protein_groups),
                                                  (ligand, [0, 1], ligand_groups)]:
                    mask = np.all(model.kdargs.ureact[:, 1] == reagent, axis=1)
                    unique = np.asarray(model.kdmap)[:len(mask)][mask]
                    self.assertEqual(len(set(unique)), expected)
                    self.assertEqual(len(model.graph), len(model.kdmap))
                    self.assertEqual(set(np.concatenate(model.kdargs.paths)), set(range(model.numkd)))

    def test_site_limit_caps_binding_and_supplies_statistical_factors(self):
        model = self.topology(protein=2, ligand=4, maxsites=2)
        self.assertTrue(np.all(model.reactions[:, 2, 1] <= 2 * model.reactions[:, 2, 0]))
        assert_array_equal(model.kdargs.nfactors[2], [1, 4, 6, 4, 1])
        agg = self.topology(protein=1, maxsites=2, maxligagg=3)
        ligand_addition = np.all(agg.reactions[:, 1] == [0, 1, 0], axis=1)
        self.assertTrue(np.all(agg.reactions[ligand_addition, 2, 1] <= 2))
        assert_array_equal(agg.kdargs.nfactors[1, :3], [1, 2, 1])

    def test_aggregation_modes_tie_constants_and_keep_hill_step(self):
        for agg, ligand, max_aggregation in [
            ("free", "free", -1), ("one", "one", 3), ("series", "series", 3), ("parallel", "parallel", 3)
        ]:
            with self.subTest(agg=agg, ligand=ligand):
                model = self.topology(protein=1, maxligagg=max_aggregation, hill=True, agg=agg, lig=ligand)
                expected = 4 if max_aggregation == -1 else max_aggregation
                self.assertEqual(model.maxligagg, expected)
                self.assertIn(("P0L0*1", "P0L0*2"), model.ugraph)
                self.assertIn(("P1L4*1", "P1L4*2"), model.graph)
                self.assertEqual(len(model.graph), len(model.kdmap))
                if ligand == "one":
                    independent = np.asarray(model.kdmap)[:len(model.ugraph)]
                    mask = np.all(model.kdargs.ureact[:, 1] == [0, 1, 0], axis=1)
                    self.assertEqual(len(set(independent[mask])), 1)
        model = self.topology(protein=1, maxligagg=3, agg="one")
        mask = np.all(model.kdargs.ureact[:, 1] == [0, 0, 1], axis=1)
        independent = np.asarray(model.kdmap)[:len(mask)]
        self.assertGreater(np.count_nonzero(mask), 1)
        self.assertEqual(len(set(independent[mask])), 1)
        with self.assertRaises(Exception):
            self.fit(numtotprot=2, maxligagg=2)

    def test_aggregation_fit_and_hill_initial_guess(self):
        model = self.fit(hill=True, plot=0, prot="free", agg="test", lig="test", preview=False)
        self.assertTrue(model.ligaggmode)
        self.assertEqual(model.numkd, 2)
        assert_allclose(model.fitgrid, self.data, atol=1e-6)

    def test_unknown_model_keywords_preserve_the_current_topology(self):
        model = self.topology(prot="series", lig="parallel")
        graph = model.ugraph
        model.SetupModel(prot="legacy", lig="legacy")
        self.assertEqual((model.protflag, model.ligflag, model.mode), (1, 3, 1))
        self.assertEqual(model.ugraph, graph)

    def test_preview_draws_normal_and_aggregation_graphs(self):
        for aggregation in (1, 2):
            with self.subTest(aggregation=aggregation):
                with self.assertRaises(SystemExit):
                    self.fit(numtotprot=1, numtotlig=2, maxligagg=aggregation, preview=True)
                self.assertIn("KD0", [text.get_text() for text in self.graph_axes.texts])

    def test_initial_model_preview_plots_without_an_interactive_backend(self):
        figure = Figure()
        with patch.object(UniFit, "plt") as pyplot, self.assertRaises(SystemExit):
            pyplot.subplot.side_effect = figure.add_subplot
            self.fit(model=1)
        self.assertEqual(len(figure.axes), 2)
        assert_allclose(figure.axes[0].lines[1].get_ydata(), figure.axes[1].lines[1].get_ydata())
        pyplot.show.assert_called_once_with()

    def test_graph_labels_and_aggregation_species_positions(self):
        nodes = ["P0L2*2", "P0L0*1", "P1L0*1", "P1L2*2", "P1L2"]
        edges = list(zip(nodes[:-1], nodes[1:]))
        for preview in (True, False):
            axes = Figure().subplots()
            if preview:
                UniFit.draw_graph_structure(edges, edges[:1], [0, 0, 1, 1], ax=axes)
            else:
                UniFit.draw_graph(edges, edges[:1], [2., 3.], [0.1, 0.2], [0, 0, 1, 1], self.header, axes, "µM")
                self.assertIn("KD1=3\n± 0.2 µM", [text.get_text() for text in axes.texts])
            positions = {text.get_text(): text.get_position() for text in axes.texts}
            self.assertEqual([positions[node] for node in nodes], [(-0.5, 2), (-0.5, 1), (0, 1), (2, 2), (2, 1)])

    def test_standalone_plot_displays_preview_and_saves_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg

        figure = Figure()
        FigureCanvasAgg(figure)
        axes = figure.subplots()
        graph = [("P1L0", "P1L1")]
        with (patch.object(UniFit.plt, "figure", return_value=figure) as new_figure,
              patch.object(UniFit.plt, "gca", return_value=axes),
              patch.object(UniFit.plt, "gcf", return_value=figure),
              patch.object(UniFit.plt, "show") as show):
            UniFit.draw_graph_structure(graph, graph, [0])
            new_figure.assert_called_once()
            show.assert_called_once_with()
            UniFit.draw_graph(graph, graph, [2.], None, [0], self.header)
        self.assertEqual(Path(self.header + "_graph.png").read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_bootstrap_uses_sample_counts_and_writes_uncertainties(self):
        draws = np.arange(self.data.size)
        with patch.object(np.random, "randint", return_value=draws) as draw:
            model = self.fit(bootnum=3, maxsites=1, preview=False, model=0, removeoutliers=True)
        self.assertEqual(draw.call_count, 3)
        draw.assert_called_with(0, self.data.size, size=self.data.size)
        assert_allclose(model.randfit, [[2.], [2.], [2.]], atol=1e-7)
        assert_allclose(np.loadtxt(self.header + "_kds.txt"), [2., 0., 2.], atol=1e-7)
        args, opts = self.histogram.histogram.call_args
        assert_allclose(args[0], [[np.log10(2)] * 3], atol=1e-7)
        self.assertEqual(opts["xlab"], "Log Micro KD")
        model.maxsites = 0
        model.PlotHist(self.histogram)
        self.assertEqual(self.histogram.histogram.call_args.kwargs["xlab"], "Log Macro KD")
        model.PlotHist()

    def test_outlier_filter_uses_log_space(self):
        model = self.topology()
        model.randfit = np.array([[x] for x in [1, 2, 1, 2, 1, 2, 1, 10000]])
        model.OutlierTest()
        assert_array_equal(model.randfit.ravel(), [1, 2, 1, 2, 1, 2, 1])
        model.OutlierTest()
        self.assertEqual(len(model.randfit), 7)

    def test_bootstrap_weighting_counts_repeated_observations(self):
        model = self.topology(protein=1, ligand=1)
        draws = [0, 0, 0, 1, 1, 5, 7, 7, 9, 9]
        with (patch.object(np.random, "randint", return_value=draws),
              patch.object(UniFit, "BootMin", return_value=[2.]) as fit_sample):
            mean, stddev = model.Bootstrap(0, 1)
        data, args, weights = fit_sample.call_args.args
        self.assertIs(data, model.data)
        self.assertIs(args, model.kdargs)
        assert_array_equal(weights, [[3, 2, 0, 0, 0], [1, 0, 2, 0, 2]])
        assert_allclose(mean, [2.])
        assert_allclose(stddev, [0.])

    def test_protein_only_dimer_fit_and_unknown_trace_label(self):
        self.protein = np.array([0.2, 0.5, 1., 3., 8.])
        self.ligand = np.zeros(5)
        kd = 2.
        free = 2 * self.protein / (1 + np.sqrt(1 + 8 * self.protein / kd))
        dimer = free**2 / kd
        self.data = np.array([free, dimer])
        model = self.fit(numtotprot=2, nodelist=[[1, 0], [2, 0]], prot="one")
        assert_allclose(model.fit[0], [kd], atol=1e-8)
        assert_allclose(model.kdargs.pfrees, free, atol=1e-8)
        assert_allclose(self.axes.lines[0].get_xdata(), self.protein)
        model.nodenames.pop()
        figure = Figure()
        axes = figure.subplots()
        with (patch.object(UniFit.plt, "figure", return_value=figure),
              patch.object(Figure, "add_subplot", return_value=axes),
              patch.object(UniFit.plt, "gca", return_value=axes),
              patch.object(UniFit.plt, "gcf", return_value=figure),
              patch.object(UniFit.plt, "show") as show):
            model.PlotTrace()
        show.assert_called_once_with()
        self.assertEqual(axes.lines[-2].get_label(), "Unknown")
        self.assertEqual(axes.get_ylabel(), "Relative Intensity")

    def test_zero_concentrations_retry_and_keep_empty_columns_finite(self):
        self.protein = self.ligand = np.zeros(5)
        self.data = np.array([[0, 3, 3, 3, 3], [0, 1, 1, 1, 1]])
        with patch.object(UniFit, "MinFree", wraps=UniFit.MinFree) as solve:
            model = self.fit(plot=0, header=None)
        assert_allclose(model.data[:, 0], [0, 0])
        assert_allclose(model.data[:, 1], [0.75, 0.25])
        assert_array_equal(model.fit[0], [1.])
        assert_array_equal(model.fitgrid, np.zeros_like(self.data))
        self.assertEqual(model.header, str(Path.cwd()))
        self.assertEqual(solve.call_count % (2 * self.data.shape[1]), 0)
        self.assertGreater(solve.call_count, 2 * self.data.shape[1])

    def test_degenerate_constants_follow_mass_action_and_zero_product(self):
        model = self.topology(protein=2, ligand=1, preview=False)
        args = model.kdargs
        assert_array_equal(args.ureact[:, 2], [[1, 1], [2, 0], [2, 1]])
        args.pconc = np.array([1., 4.])
        args.lconc = np.array([0., 2.])
        args.pfrees, args.lfrees = args.pconc, args.lconc
        assert_allclose(UniFit.GetDegenKD(np.array([2., 3., 4.]), args), [3.])

        kds = np.array([2., 3., 4.])
        grid, protein, ligand = UniFit.MakeGrid(2., 3., args.ureact, args.nprottab, args.nligtab,
                                               args.paths, kds, None)
        assert_allclose(grid, [[0, 3], [2, 3], [4 / 3, 1]])
        assert_allclose(UniFit.GetFree([2., 3.], protein, ligand, args.ureact, args.nprottab, args.nligtab,
                                      args.paths, kds, None), [0, 0])
        kds[0] = 0
        grid, _, _ = UniFit.MakeGrid(2., 3., args.ureact, args.nprottab, args.nligtab, args.paths, kds, None)
        self.assertEqual(grid[1, 1], 0)

    def test_negative_equilibrium_constants_are_penalized(self):
        args = self.topology(protein=1, ligand=1).kdargs
        weights = np.array([0.5, 2.])
        error = UniFit.GetError(self.data[:, 1], 1., 0., args.ureact, args.nprottab, args.nligtab,
                               args.paths, np.array([-1.]), weights, args.nodelist, None)
        assert_allclose(error, weights * UniFit.sys.maxsize)

    def test_numeric_helpers(self):
        a = np.array([3., 6.])
        assert_array_equal(UniFit.safedivide(a, 3), [1, 2])
        unchanged = UniFit.safedivide(a, 0)
        assert_array_equal(unchanged, a)
        self.assertFalse(np.shares_memory(unchanged, a))
        self.assertEqual(UniFit.fixlists([7, 3, 7], [[7, 3], [7]]), ([1, 0, 1], [[1, 0], [1]]))
        assert_array_equal(UniFit.sortarray(np.array([[2, 9], [1, 3], [1, 5]])), [[1, 3], [1, 5], [2, 9]])
