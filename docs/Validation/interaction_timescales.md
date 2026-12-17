# Validation: interaction timescales

Source: `src/morrigan/interaction_timescales.py`. Tests: `tests/test_interaction_timescales.py`.

| Test | Pin | Authority |
| --- | --- | --- |
| `test_tau_vis_pins_its_closed_form` | 1.74771e11 s for two Earths at 0.95/1.05 au, e = 0.05; exact rep_e^4 scaling | Kimura et al. (2025a)[^cite-kimura2025a], eqs. 8-10, 23 |
| `test_tau_vis_pins_its_closed_form` (unequal-mass case) | 6.41894e9 s for 1 and 10 Earth masses at e = 0.001 | Kimura et al. (2025a)[^cite-kimura2025a], eq. 6 |
| `test_tau_col_pins_and_returns_a_time_not_a_rate` | 1.97470e12 s for the equal-mass pair; 2.43544e11 s for 1 and 10 Earth masses at e = 0.001 | Kimura et al. (2025a)[^cite-kimura2025a], eqs. 6, 11 |
| `test_interaction_wrapper_pins_the_analytic_stability_boundary` | Stability flips inside the bracket \[4.95, 5.10\] around the analytic root x_crit = 5.0332 for e = 2h | Kimura et al. (2025a)[^cite-kimura2025a], eq. 28 |

Eq. 6 is resolved only by the unequal-mass pins. Eq. 23 takes the larger of `sum(e_cross)` and `sum(e)`, and for the equal-mass reference pair those agree to within one bit, so the crossing eccentricities do not set `rep_e` there. Both timescales carry the shared denominator, so each is pinned separately: the swapped-denominator variant lands 4.8 % away for the viscous timescale and 2.4 % away for the collision timescale.

Guards: the factor-3 variant and dropped-2pi variant of the viscous timescale, the forgotten rate inversion of the collision timescale (twenty-five orders of magnitude), and the wrong-constant variants of the stability criterion, whose roots (4.62 and 5.77) fall outside the bracket. The Petit et al. (2020)[^cite-petit2020] crossing time is ordered across 4, 6, and 8 mutual Hill radii, with its overlap (0.0) and stable (1e20) sentinels asserted exactly.

[^cite-kimura2025a]: T. Kimura, H. Hoshino, E. Kokubo, Y. Matsumoto, M. Ikoma, *[Semi-analytical Model for the Dynamical Evolution of Planetary Systems via Giant Impacts](https://doi.org/10.3847/1538-4357/ade992)*, The Astrophysical Journal, 989, 109, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989..109K/abstract).

[^cite-petit2020]: A. C. Petit, G. Pichierri, M. B. Davies, A. Johansen, *[The path to instability in compact multi-planetary systems](https://doi.org/10.1051/0004-6361/202038764)*, Astronomy & Astrophysics, 641, A176, 2020. [SciX](https://scixplorer.org/abs/2020A%26A...641A.176P/abstract).
