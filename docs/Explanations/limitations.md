# Limitations

Morrigan is a statistical model of the giant-impact phase, not an N-body integrator. Its approximations are inherited from <span id="fnref:cite-kimura2025"></span>Kimura et al. (2025a)[^cite-kimura2025a] and from the choices of this implementation; the ones a user should hold in mind are listed here.

## Dynamical approximations

- **Semi-analytic timing.** Instability times come from the Petit et al. (2020)[^cite-petit2020] crossing-time fit and calibrated interaction timescales, not from direct integration. Individual system histories are statistical realisations; only ensemble statistics are meaningful for comparison with N-body results.
- **Perfect merging.** Collisions always merge the pair. There is no fragmentation, no hit-and-run channel, and no debris, so a body only ever grows: the merged mass is the exact sum of the two, and mass leaves a system only when a body is ejected or falls into the star.
- **Single impact angle.** One configured impact angle applies to every collision of a run; the model does not draw a distribution of impact geometries.
- **Linear secular theory.** Eccentricities between events follow the Laplace-Lagrange solution, which is linear in eccentricity and excludes inclination; the model is two-dimensional, and radially overlapping neighbours are simply decoupled from the secular solution.
- **No dissipation.** There is no gas drag, no tidal damping, and no dynamical friction from a planetesimal population. Only mergers, ejections and the star-infall cutoff remove excitation. An eccentricity driven past unity can cause an ejection, as in Kimura et al. (2025b)[^cite-kimura2025b]. Scattering that leaves an orbit hyperbolic can also cause an ejection.

## Atmospheres

- **The model carries no atmosphere.** Bodies are bare: a mass is a bulk mass, a radius follows from it at the configured bulk density, and no envelope is tracked or shed. A giant impact erodes a real atmosphere, and that erosion is applied downstream by the consumer rather than here; in a coupled PROTEUS run it comes from `zephyrus.collision.mass_loss`, evaluated from the impact geometry each record carries. The scaling law itself is Kegerreis et al. (2020)[^cite-kegerreis2020].
- Bodies are bulk objects in the dynamics too: radii do not distinguish a rocky core from an envelope, so a body with a heavy envelope is represented by its bulk mass and radius alone.

## Impact melt

- **A bulk melt fraction only.** The melt fraction is the mantle-averaged energy criterion of Nakajima et al. (2021)[^cite-nakajima2021], a mean energy gain over $E_M$, a value the authors call not well constrained; the shape of the melt pool and the pressure at its base (their eqs. 9 to 11 and 13 in arXiv:2004.04269v2) are not computed. The fit is least certain for grazing impacts: the relative 1-sigma of the internal energy fit grows from 0.06 head-on to 0.63 at 90°. The merging coefficients of Nakajima et al. come from impacts at the escape speed only, so a merger faster than that is outside their data even when it is below the critical speed and inside the flagged range.
- **Merging coefficients for every merger.** A collision faster than the Genda et al. (2012)[^cite-genda2012] critical speed would be a hit-and-run in the SPH runs; Morrigan merges it and evaluates the merging fit, flagged by `above_v_cr`. Outside the campaign's mass, mass-ratio and speed range the fit is extrapolated and `melt_in_range` is false; the merging fit itself comes from the runs at $v_\mathrm{imp} = v_\mathrm{esc}$.

## Numerical conventions

- The gravitational constant is carried at three significant figures (6.67e-11), the au as 1.5e11 m (0.27 % from the defined value), and the year as 365 days; results agree with CODATA-constant implementations only to the corresponding relative level, which matters when cross-checking against other codes.
- All Monte Carlo draws share numpy's global random state, seeded per system. Library code must never reseed mid-run; a hidden reseed would silently correlate ensemble members.
- Ejections remove the body excited past unity eccentricity; its unbound orbit is not followed, and the survivor's orbit conserves the pair's orbital energy at the moment of the event.
- The excitation applied to a pair before a collision is drawn without an upper bound, and so is the fallback taken when no draw satisfies the overlap condition. A body can therefore enter the collision branch already past unity eccentricity, which the ejection branch treats as grounds for removing it: the two branches disagree about what an unbound orbit means. Such a body is removed on the same step by the perihelion cut, so it does not survive to be reported, and the impact histories `run_system` returns are unaffected. A caller reading the raw merger list rather than the returned histories can see an eccentricity at or above one and should check for it.

## References

[^cite-kimura2025a]: T. Kimura, H. Hoshino, E. Kokubo, Y. Matsumoto, M. Ikoma, *[Semi-analytical Model for the Dynamical Evolution of Planetary Systems via Giant Impacts](https://doi.org/10.3847/1538-4357/ade992)*, The Astrophysical Journal, 989, 109, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989..109K/abstract). <span id="fn:cite-kimura2025"></span>

[^cite-petit2020]: A. C. Petit, G. Pichierri, M. B. Davies, A. Johansen, *[The path to instability in compact multi-planetary systems](https://doi.org/10.1051/0004-6361/202038764)*, Astronomy & Astrophysics, 641, A176, 2020. [SciX](https://scixplorer.org/abs/2020A%26A...641A.176P/abstract).

[^cite-kimura2025b]: T. Kimura, E. Kokubo, Y. Matsumoto, C. Mordasini, M. Ikoma, *[Semianalytical Model for the Dynamical Evolution of Planetary Systems. II. Application to Systems Formed by a Planet Formation Model](https://doi.org/10.3847/1538-4357/adef15)*, The Astrophysical Journal, 989, 117, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...989..117K/abstract). [arXiv:2507.03906](https://arxiv.org/abs/2507.03906).

[^cite-kegerreis2020]: J. A. Kegerreis, V. R. Eke, D. C. Catling, R. J. Massey, L. F. A. Teodoro, K. J. Zahnle, *[Atmospheric erosion by giant impacts onto terrestrial planets: a scaling law for any speed, angle, mass, and density](https://doi.org/10.3847/2041-8213/abb5fb)*, The Astrophysical Journal Letters, 901, L31, 2020. [SciX](https://scixplorer.org/abs/2020ApJ...901L..31K/abstract).

[^cite-nakajima2021]: M. Nakajima, G. J. Golabek, K. Wünnemann, D. C. Rubie, C. Burger, H. J. Melosh, S. A. Jacobson, L. Manske, S. D. Hull, *[Scaling laws for the geometry of an impact-induced magma ocean](https://doi.org/10.1016/j.epsl.2021.116983)*, Earth and Planetary Science Letters, 568, 116983, 2021. [SciX](https://scixplorer.org/abs/2021E%26PSL.56816983N/abstract).

[^cite-genda2012]: H. Genda, E. Kokubo, S. Ida, *[Merging Criteria for Giant Impacts of Protoplanets](https://doi.org/10.1088/0004-637x/744/2/137)*, The Astrophysical Journal, 744, 137, 2012. [SciX](https://scixplorer.org/abs/2012ApJ...744..137G/abstract).
