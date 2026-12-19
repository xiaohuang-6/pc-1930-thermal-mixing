# Work and verification summary

The local second-order perturbative calculation contains 288 symmetric two-channel response matrices. A comparison of the tabulated conductivity ratio with the smaller diffusion eigenvalue raised the issue of their respective meanings. In each row the faster component carries more than 84.5 percent of the initial normalized density signal in the chemical-potential preparation. The distinction between an early charge slope and late modal decay is already part of Hubbard transport literature. The proof addresses the precision needed to infer each quantity in a specified bounded-error model.

The analysis uses a static change of basis, three moments of the charge spectral measure and two semigroup perturbations. Interpolation avoids dividing by a vanishing mode weight for the charge target. A common noisy observation compatible with two different generators establishes the mode-specific lower bounds. All derivations appear in submission/proof.md.

The supplementary verifier checks rational identities and compares independently computed rates with archived values. The largest relative discrepancy is below 8 × 10⁻⁸. The small half-filled off-diagonal entries are treated as numerical imperfections. A GitHub issue search in OpenRSI-Foundation/physics-commons for PC-1930 in titles returned no matching prior submission at review time. No priority claim is inferred from that search.

The checks use Python standard-library modules. The local numerical provenance is recorded by SHA-256 of the original solver and its full output, respectively.

~~~
74022c7925a7ce4dae1e1c045eebcdf5fbc3330ba9e9fab1db371ade5fe65a02  solve.cpp
eef119b3cee9b0ddcb61d9c666f1bee76be40dad29ed69d6ee812edaf0b8ba99  results.json
~~~
