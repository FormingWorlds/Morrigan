# Validation anchors

Every physics source file in Morrigan carries at least one test pinned against a published benchmark, an analytical limit, or a cross-implementation cross-check, tagged `@pytest.mark.reference_pinned`. The pages in this section are the per-source inventory: what is pinned, against what authority, and in which test. The companion marker `@pytest.mark.physics_invariant` tags every test that asserts a physical invariant (conservation, positivity or boundedness, monotonicity or symmetry, or a discriminating pinned value); the reference-pinned tests are the subset whose authority is external to the implementation.

| Source file | Anchor | Authority |
| --- | --- | --- |
| [helper_functions.py](helper_functions.md) | Kepler's third law, the Earth Hill radius, the Earth mean radius | Analytical limits and published values |
| [interaction_timescales.py](interaction_timescales.md) | Timescale closed forms; the analytic stability boundary | Kimura et al. (2025a)[^cite-kimura2025a] eqs. 6-11, 23, 28 |
| [crossing_pair.py](crossing_pair.md) | Perihelion-gap pair selection | Kimura et al. (2025a)[^cite-kimura2025a] eq. 4 |
| [secular_solution.py](secular_solution.md) | Epoch recovery of the eigen-decomposition | Laplace-Lagrange theory (Murray & Dermott 1999[^cite-murray1999]) |
| [merge_embryo.py](merge_embryo.md) | The contact-speed floor; the merged orbit | Analytical limit; Kimura et al. (2025a)[^cite-kimura2025a] eq. 16 |
| [orbit_cross_K25.py](orbit_cross_K25.md) | Scattering conservation of the mass-weighted orbit sum | Kimura et al. (2025a)[^cite-kimura2025a] eqs. 18-20 |
| [impact_melt.py](impact_melt.md) | The bulk melt fraction, its 1-sigma, dIE and h on 120 cases | Cross-implementation check against MeltScalingLaw (Nakajima et al. 2021[^cite-nakajima2021]) |
| [driver.py](driver.md) | Record self-consistency against the mutual escape speed | Analytical limit |
| [Ensemble statistics](ensemble_statistics.md) | The eq. 37 coefficient; Hill-scaled endstates of the S0-like ensemble | Kimura et al. (2025a)[^cite-kimura2025a] eqs. 33-37, Table 1 |

The punch list of sources still lacking a pin is reported by `python tools/check_test_quality.py --reference-pinned-status`; it is empty at the current state of the suite.

[^cite-kimura2025a]: T. Kimura, H. Hoshino, E. Kokubo, Y. Matsumoto, M. Ikoma, *[Semi-analytical Model for the Dynamical Evolution of Planetary Systems via Giant Impacts](https://doi.org/10.3847/1538-4357/ade992)*, The Astrophysical Journal, 989, 109, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989..109K/abstract).

[^cite-murray1999]: C. D. Murray, S. F. Dermott, *[Solar System Dynamics](https://doi.org/10.1017/cbo9781139174817)*, Cambridge University Press, 1999. [SciX](https://scixplorer.org/abs/1999ssd..book.....M/abstract).

[^cite-nakajima2021]: M. Nakajima, G. J. Golabek, K. Wünnemann, D. C. Rubie, C. Burger, H. J. Melosh, S. A. Jacobson, L. Manske, S. D. Hull, *[Scaling laws for the geometry of an impact-induced magma ocean](https://doi.org/10.1016/j.epsl.2021.116983)*, Earth and Planetary Science Letters, 568, 116983, 2021. [SciX](https://scixplorer.org/abs/2021E%26PSL.56816983N/abstract).
