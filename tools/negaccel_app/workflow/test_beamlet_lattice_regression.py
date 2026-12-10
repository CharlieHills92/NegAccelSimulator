"""Regression tests for the multi-beamlet aperture lattice.

The lattice is the one place where the grid geometry and the beam have to agree on
arithmetic. The geometry folds a sampling point onto the nearest whole multiple of the
pitch (``round(x/aperture_xdist)`` in geom/geom_function.h), while the beam is placed by
:func:`axis_node_indices` here on the Python side. If the two ever disagree about where a
node is, every beamlet of the affected lattice is aimed at metal -- and nothing else in
the suite would notice, because the case still materialises cleanly and the solver still
runs. These tests pin the agreement down.
"""

from __future__ import annotations

import copy
import json
import unittest
from pathlib import Path

from . import WorkflowError, authored_to_runtime_case
from .domains.beamlets import (
    axis_node_indices,
    beamlet_count,
    beamlet_nodes,
    beamlet_offsets,
    expand_sources_over_beamlets,
    geometry_full_aperture_indices,
    normalize_beamlet_pattern,
)

PITCH_X = 0.02
PITCH_Y = 0.015
# Small enough that a lattice still fits the example case's 30 mm domain.
END_TO_END_PITCH = 0.008


def _pattern(**overrides):
    pattern = {
        "enabled": True,
        "layout": "rectangular-grid",
        "countX": 3,
        "countY": 2,
        "pitchXMeters": PITCH_X,
        "pitchYMeters": PITCH_Y,
    }
    pattern.update(overrides)
    return pattern


class AxisNodeIndexTest(unittest.TestCase):
    """Where a lattice puts its nodes along one axis."""

    def test_count_is_exact_for_every_parity(self) -> None:
        for count in range(1, 13):
            self.assertEqual(count, len(axis_node_indices(count)), f"count={count}")

    def test_indices_are_contiguous_and_sorted(self) -> None:
        for count in range(1, 13):
            indices = axis_node_indices(count)
            self.assertEqual(list(range(indices[0], indices[0] + count)), indices)

    def test_odd_count_is_centred_on_the_origin(self) -> None:
        self.assertEqual([-2, -1, 0, 1, 2], axis_node_indices(5))
        self.assertEqual([0], axis_node_indices(1))
        # A beamlet sits on the machine axis exactly when the count is odd.
        for count in (1, 3, 5, 7, 9):
            self.assertIn(0, axis_node_indices(count))

    def test_even_count_is_floor_centred_not_straddling(self) -> None:
        """An even group is shifted half a pitch toward -x, not split about the origin.

        This is the behaviour the commented-out ``(N_aperture_x+1) % 2`` half-pitch offset
        in geom/geom_function.h would overturn. It must not be reinstated: see
        test_every_node_is_a_whole_multiple_of_the_pitch for what breaks if it is.
        """
        self.assertEqual([-2, -1, 0, 1], axis_node_indices(4))
        self.assertEqual([-1, 0], axis_node_indices(2))
        for count in (2, 4, 6, 8):
            indices = axis_node_indices(count)
            self.assertIn(0, indices, "even group keeps a node on the origin")
            self.assertEqual(count // 2, -indices[0], "shifted toward -x by half the span")

    def test_every_node_is_a_whole_multiple_of_the_pitch(self) -> None:
        """The invariant the geometry depends on, for both parities.

        geom_function.h folds a point with round(x/pitch), so an aperture exists only at a
        whole multiple of the pitch. A half-integer node would place the beamlet midway
        between two apertures -- that is, on the grid.
        """
        for count_x in range(1, 9):
            for count_y in range(1, 9):
                pattern = _pattern(countX=count_x, countY=count_y)
                for dx, dy, column, row in beamlet_nodes(pattern):
                    self.assertAlmostEqual(dx / PITCH_X, round(dx / PITCH_X), places=12,
                                           msg=f"dx off-lattice for {count_x}x{count_y}")
                    self.assertAlmostEqual(dy / PITCH_Y, round(dy / PITCH_Y), places=12,
                                           msg=f"dy off-lattice for {count_x}x{count_y}")
                    self.assertEqual(column * PITCH_X, dx)
                    self.assertEqual(row * PITCH_Y, dy)

    def test_grid_and_beam_open_the_same_nodes(self) -> None:
        """What the metal opens and where the beam is aimed must be the same set.

        These were once different for even counts -- the patterned region was measured from
        the origin, which sliced the outermost apertures of an even group in half.
        """
        for count in range(1, 13):
            self.assertEqual(axis_node_indices(count),
                             geometry_full_aperture_indices(count), f"count={count}")


class BeamletNodeTest(unittest.TestCase):
    """Placement of the lattice as a whole."""

    def test_count_is_the_product_of_the_two_axes(self) -> None:
        for count_x, count_y in ((1, 1), (5, 1), (1, 16), (3, 2), (4, 4)):
            pattern = _pattern(countX=count_x, countY=count_y)
            self.assertEqual(count_x * count_y, beamlet_count(pattern))

    def test_nodes_are_unique(self) -> None:
        offsets = beamlet_offsets(_pattern(countX=5, countY=4))
        self.assertEqual(len(offsets), len(set(offsets)))

    def test_row_major_ordering(self) -> None:
        """Rows vary slowest, columns fastest -- beamletIndex depends on it."""
        nodes = beamlet_nodes(_pattern(countX=3, countY=2))
        self.assertEqual([(-1, -1), (0, -1), (1, -1), (-1, 0), (0, 0), (1, 0)],
                         [(column, row) for _dx, _dy, column, row in nodes])

    def test_pattern_offset_shifts_the_whole_lattice(self) -> None:
        plain = beamlet_offsets(_pattern(countX=3, countY=3))
        shifted = beamlet_offsets(_pattern(countX=3, countY=3,
                                           xOffsetMeters=0.001, yOffsetMeters=-0.002))
        for (x0, y0), (x1, y1) in zip(plain, shifted):
            self.assertAlmostEqual(x0 + 0.001, x1, places=12)
            self.assertAlmostEqual(y0 - 0.002, y1, places=12)

    def test_single_layout_is_one_node_at_the_offset(self) -> None:
        nodes = beamlet_nodes({"layout": "single", "xOffsetMeters": 0.004,
                               "yOffsetMeters": 0.005})
        self.assertEqual([(0.004, 0.005, 0, 0)], nodes)

    def test_staggered_rows_alternate_the_shift(self) -> None:
        shift = 0.003
        nodes = beamlet_nodes(_pattern(layout="staggered-grid", countX=2, countY=4,
                                       rowShiftXMeters=shift))
        by_row: dict[int, set[float]] = {}
        for dx, _dy, column, row in nodes:
            by_row.setdefault(row, set()).add(round(dx - column * PITCH_X, 12))
        for row, shifts in by_row.items():
            self.assertEqual(1, len(shifts), "one shift per row")
            expected = -shift if row % 2 == 0 else shift
            self.assertAlmostEqual(expected, shifts.pop(), places=12)

    def test_rectangular_layout_ignores_row_shift(self) -> None:
        nodes = beamlet_nodes(_pattern(countX=2, countY=2, rowShiftXMeters=0.003))
        for dx, _dy, column, _row in nodes:
            self.assertAlmostEqual(column * PITCH_X, dx, places=12)


class PatternNormalizationTest(unittest.TestCase):
    def test_absent_or_disabled_stays_single_beamlet(self) -> None:
        self.assertIsNone(normalize_beamlet_pattern(None))
        self.assertIsNone(normalize_beamlet_pattern({}))
        self.assertIsNone(normalize_beamlet_pattern({"enabled": False, "countX": 4}))

    def test_unsupported_layout_is_rejected(self) -> None:
        with self.assertRaises(WorkflowError) as ctx:
            normalize_beamlet_pattern(_pattern(layout="hexagonal"))
        self.assertIn("layout", str(ctx.exception))

    def test_non_positive_pitch_is_rejected(self) -> None:
        for bad in (0.0, -PITCH_X):
            with self.assertRaises(WorkflowError) as ctx:
                normalize_beamlet_pattern(_pattern(pitchXMeters=bad))
            self.assertIn("pitch", str(ctx.exception))

    def test_count_must_be_a_positive_integer(self) -> None:
        for bad in (0, -3):
            with self.assertRaises(WorkflowError):
                normalize_beamlet_pattern(_pattern(countX=bad))


class SourceExpansionTest(unittest.TestCase):
    def _source(self) -> dict:
        return {
            "id": "hminus",
            "name": "H- core",
            "particleCount": 5000,
            "currentDensityAm2": 355.0,
            "uniform": {"centerMeters": [0.0, 0.0, 0.001]},
        }

    def test_one_copy_per_node_with_sequential_index(self) -> None:
        pattern = _pattern(countX=3, countY=2)
        expanded = expand_sources_over_beamlets([self._source()], pattern)

        self.assertEqual(6, len(expanded))
        self.assertEqual([1, 2, 3, 4, 5, 6], [s["beamletIndex"] for s in expanded])
        self.assertEqual(len(expanded), len({s["id"] for s in expanded}), "ids unique")

    def test_tags_match_the_lattice_node(self) -> None:
        pattern = _pattern(countX=3, countY=2)
        expanded = expand_sources_over_beamlets([self._source()], pattern)

        for source, (dx, dy, column, row) in zip(expanded, beamlet_nodes(pattern)):
            self.assertEqual(column, source["beamletColumn"])
            self.assertEqual(row, source["beamletRow"])
            centre = source["uniform"]["centerMeters"]
            self.assertAlmostEqual(dx, centre[0], places=12)
            self.assertAlmostEqual(dy, centre[1], places=12)
            self.assertAlmostEqual(0.001, centre[2], places=12, msg="z is not moved")

    def test_current_and_particle_count_are_per_beamlet(self) -> None:
        """Deliberately not divided: beamlet N must match the same beamlet run alone."""
        expanded = expand_sources_over_beamlets([self._source()], _pattern(countX=4, countY=4))
        for source in expanded:
            self.assertEqual(5000, source["particleCount"])
            self.assertEqual(355.0, source["currentDensityAm2"])

    def test_single_node_pattern_returns_sources_untouched(self) -> None:
        sources = [self._source()]
        result = expand_sources_over_beamlets(sources, {"layout": "single"})
        self.assertIs(sources, result)

    def test_sources_do_not_share_mutable_state(self) -> None:
        expanded = expand_sources_over_beamlets([self._source()], _pattern(countX=2, countY=1))
        expanded[0]["uniform"]["centerMeters"][0] = 99.0
        self.assertNotEqual(99.0, expanded[1]["uniform"]["centerMeters"][0])


class BeamletEndToEndTest(unittest.TestCase):
    """The lattice survives a full authoring -> runtime materialization."""

    @classmethod
    def setUpClass(cls) -> None:
        repo_root = Path(__file__).resolve().parents[3]
        with (repo_root / "negaccel-authoring.example.json").open("r", encoding="utf-8") as handle:
            cls.example = json.load(handle)

    def _case_with_beamlets(self, **overrides) -> dict:
        """Example case with a lattice that fits inside its domain.

        The shipped source is a 20 mm square in a 30 mm domain, which leaves no room for a
        second beamlet at any useful pitch, so the footprint is shrunk here. The pitches
        used by the pure-lattice tests above are deliberately larger than this domain --
        that arithmetic does not care about the domain, and this one does.
        """
        case = copy.deepcopy(self.example)
        source = case["particles"]["sources"][0]
        source["uniform"]["widthMeters"] = 0.006
        source["uniform"]["heightMeters"] = 0.006
        case["particles"]["beamlets"] = _pattern(
            pitchXMeters=END_TO_END_PITCH, pitchYMeters=END_TO_END_PITCH, **overrides)
        return case

    def test_runtime_case_carries_one_source_per_beamlet(self) -> None:
        runtime = authored_to_runtime_case(self._case_with_beamlets(countX=3, countY=2))
        sources = runtime["particleSources"]

        self.assertEqual(6, len(sources))
        self.assertEqual([1, 2, 3, 4, 5, 6], [s["beamletIndex"] for s in sources])

    def test_lattice_wider_than_the_domain_is_rejected(self) -> None:
        """A beamlet placed outside the domain must fail the case, not seed bad particles.

        Worth pinning: the footprint check runs on the expanded source list, so it is the
        only thing standing between an over-wide lattice and particles created outside the
        mesh. Expanding first and validating second is what makes that work.
        """
        case = self._case_with_beamlets(countX=9, countY=1)
        with self.assertRaises(WorkflowError) as ctx:
            authored_to_runtime_case(case)
        message = str(ctx.exception)
        self.assertIn("outside geometry.domain", message)
        # The offending source is one of the expanded copies, which carry a "-bN" id suffix.
        self.assertIn("-b", message)

    def test_single_beamlet_case_is_unchanged_by_the_feature(self) -> None:
        baseline = authored_to_runtime_case(copy.deepcopy(self.example))
        disabled = copy.deepcopy(self.example)
        disabled["particles"]["beamlets"] = {"enabled": False, "countX": 4, "countY": 4}

        self.assertEqual(baseline, authored_to_runtime_case(disabled))

    def test_every_runtime_source_sits_on_the_lattice(self) -> None:
        case = self._case_with_beamlets(countX=3, countY=3)
        base_centre = case["particles"]["sources"][0]["uniform"]["centerMeters"]
        runtime = authored_to_runtime_case(case)

        for source in runtime["particleSources"]:
            centre = source["uniform"]["centerMeters"]
            dx = centre[0] - base_centre[0]
            dy = centre[1] - base_centre[1]
            self.assertAlmostEqual(dx / END_TO_END_PITCH, round(dx / END_TO_END_PITCH), places=9)
            self.assertAlmostEqual(dy / END_TO_END_PITCH, round(dy / END_TO_END_PITCH), places=9)


if __name__ == "__main__":
    unittest.main()
