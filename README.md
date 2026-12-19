# PC-1930 — Which diffusion exponent can a density grating resolve?

[Proof and example](submission/proof.md) · [Supplementary verifier](submission/verify.py) · [Recorded checks](check_output.txt)

## Claim

This partial result concerns the comparison protocol in [PC-1930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1930). In a two-mode charge–heat diffusion model, three equally spaced normalized charge observations determine the Nernst–Einstein coefficient with a uniform linear error bound on a fixed positive spectral interval. Even the entire trace can lose order r⁻² in estimating the slow mode, where r is the scale of the mixing after static calibration. The corresponding worst-case loss is order r⁻¹ with an added cross response and order one with the full symmetric response. The rates saturate at constant error. They also apply to logarithmic temperature secants.

The proof separates a stable physical observable from a potentially ill-conditioned modal fit. The statistical model allows bounded deterministic errors, with a known static calibration. It does not quantify microscopic vertex corrections or decide the true Hubbard scaling exponent. The illustrative numerical table uses a dressed bubble and has no points above U/t = 5.

## Reproduce

Run the standard-library verifier from this directory with assertions enabled.

~~~sh
sh verify.sh
~~~

It evaluates 100 exact rational moment tests, 900 numerical comparisons to the semigroup perturbation bounds, an ambiguity example, and all 288 rows of [the local bubble table](submission/bubble_table.json). The example table has U, T, target and achieved density, the three entries of the symmetric current matrix, susceptibility data, three archived rates and the maximum local spectral normalization error field. The U and T units set hopping to one. The matrix reconstruction is independent of the archived eigenvalues. The code uses those values only as a comparison. The accompanying output includes all 24 sets of two-temperature secants.

The theorem uses no numerical inputs. These checks do not replace expert review of the proof. The verifier recomputes diagnostics from the supplied table. It does not rerun the original many-body approximation.

## Sources

- Y. Eom et al., [Strange diffusivity of incoherent metal in half-filled two-dimensional Hubbard model](https://arxiv.org/abs/2509.00281).
- P. T. Brown et al., [Bad metallic transport in a cold atom Fermi-Hubbard system](https://arxiv.org/abs/1802.09456).
- M. Ulaga, J. Mravlje and J. Kokalj, [Thermoelectric effect on diffusion in the two-dimensional Hubbard model](https://arxiv.org/abs/2307.05320), especially the discussion of time-dependent mode mixing and density-grating fits.
- R. Katz, N. Diab and D. Batenkov, [On the accuracy of Prony’s method for recovery of exponential sums with closely spaced exponents](https://arxiv.org/abs/2302.05883), for methodological context.

Text and data under CC BY 4.0. Code under Apache-2.0.
