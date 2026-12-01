"""The default event cutoff is uniform, while explicit overrides still work."""

import numpy as np
import pytest

from mappa import AAMProblem, AAMSearchConfig, MolecularEndpoint
from mappa.cli import _parser
from mappa.mappa_core.post_processing.decoder.events import SignedEventIndex, classify_bonds
from mappa.mappa_core.post_processing.decoder.records import EventDecodeConfig
from mappa.mappa_core.post_processing.hierarchical_mapping import RefinementConfig


@pytest.mark.parametrize("element", ["C", "Fe", "B"])
@pytest.mark.parametrize(("delta", "count"), [(0.4, 0), (0.5, 0), (0.6, 1)])
def test_uniform_default_delta_wbo(element, delta, count):
    elements = (element, "O")
    coordinates = np.zeros((2, 3))
    before = np.zeros((2, 2))
    after = np.array([[0.0, delta], [delta, 0.0]])
    problem = AAMProblem(MolecularEndpoint(elements, coordinates, before),
                         MolecularEndpoint(elements, coordinates, after))
    search = AAMSearchConfig()
    decode = EventDecodeConfig()
    refine = RefinementConfig()
    cli = _parser().parse_args([])
    policies = [(search.event_threshold, search.fractional_bond_event_threshold),
                (decode.threshold, decode.fractional_bond_threshold),
                (refine.threshold, refine.fractional_bond_threshold),
                (cli.event_threshold, cli.fractional_bond_event_threshold)]
    assert policies == [(0.5, 0.5)] * len(policies)
    assert SignedEventIndex(problem).counts([[0, 1]]).tolist() == [[0, count]]
    assert len(classify_bonds({0: 0, 1: 1}, before, after, elements_R=elements,
                              elements_P=elements)[1]) == count
    assert _parser().parse_args(["--metal-event-threshold", "0.3"]).fractional_bond_event_threshold == 0.3
