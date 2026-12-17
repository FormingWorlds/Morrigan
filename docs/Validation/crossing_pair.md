# Validation: crossing-pair scheduler

Source: `src/morrigan/crossing_pair.py`. Tests: `tests/test_crossing_pair.py`.

| Test | Pin | Authority |
| --- | --- | --- |
| `test_pair_selection_follows_the_perihelion_gap_geometry` | On the unstable triplet (1.0, 1.06, 1.13) au, e = 0.05 on the outer body flips the selection from the inner to the outer pair | Kimura et al. (2025a)[^cite-kimura2025a], eq. 4 |

The flip discriminates the perihelion-gap geometry from plain semi-major-axis differences, which order the gaps the other way in this triplet. The two-body branches are pinned alongside: a stable pair defers to the 1e20 sentinel, an unstable pair schedules at exactly 1.5 t, and a packed five-planet system must schedule finite forward events that respond to packing.

[^cite-kimura2025a]: T. Kimura, H. Hoshino, E. Kokubo, Y. Matsumoto, M. Ikoma, *[Semi-analytical Model for the Dynamical Evolution of Planetary Systems via Giant Impacts](https://doi.org/10.3847/1538-4357/ade992)*, The Astrophysical Journal, 989, 109, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989..109K/abstract).
