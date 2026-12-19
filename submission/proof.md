# Which diffusion exponent can a density grating resolve?

**A partial identification result for [Physics Commons PC-1930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1930)**

## Summary

In a two-component diffusive regime with charge and heat, the conductivity-to-compressibility ratio and the slowest modal diffusivity can behave very differently as the thermoelectric mixing vanishes. We give deterministic worst-case error bounds for both, with no lower bound on the splitting between the two rates. Three equally spaced charge samples suffice for stable recovery of the conductivity ratio, even when an individual mode becomes invisible. In contrast, a mixing coefficient of size $r$ amplifies charge-only uncertainty in the slow rate by order $r^{-2}$. Measuring the cross response changes this to $r^{-1}$ and including the heat autocorrelation removes that loss. The lower bounds hold even if every nonnegative time is observed. The same distinction applies to temperature exponents defined by two fixed endpoint temperatures.

This addresses the comparison of charge diffusivities away from particle-hole symmetry. The theorem assumes two-mode linear hydrodynamics and gives no microscopic derivation of a Hubbard exponent. The illustrative perturbative transport matrix below has no current-vertex corrections and stops at $U/t=5$.

## 1. From the experimental protocol to the inverse problem

The physical motivation is the comparison between the half-filled calculation of [Eom et al.](https://arxiv.org/abs/2509.00281) and the doped-atom measurements of [Brown et al.](https://arxiv.org/abs/1802.09456). [Ulaga, Mravlje and Kokalj](https://arxiv.org/abs/2307.05320) already analyze the two decay scales and fitting-time dependence in the Hubbard model. Our question concerns identifiability under bounded observation error. Recovery of two exponentials from moments is a classical Prony problem. For context on noisy exponential recovery see [Katz, Diab and Batenkov](https://arxiv.org/abs/2302.05883). The analysis below uses real dissipative responses with a symmetric transport representation.

Let $u$ be the pair of conserved density fluctuations in a charge and heat basis. Assume the linear response equation
$$
\partial_s u=-M C^{-1}u,\qquad s=|q|^2 t_{\rm obs},
$$
where $M,C$ are real symmetric positive definite and $C$ is the static susceptibility in the conjugate source convention. We take the hydrodynamic scaling limit so that current transients and finite-wavevector errors are absent or separately bounded. The time derivative below refers to this scaling limit.

Set $\chi=C_{11}$, $\kappa=C_{12}/\chi$, $h=C_{22}-C_{12}^2/\chi$. Define
$$
R=\begin{pmatrix}1/\sqrt{\chi}&0\\-\kappa/\sqrt h&1/\sqrt h\end{pmatrix},\quad
RCR^T=I,\quad
A=RMR^T=\begin{pmatrix}a&b\\ b&c\end{pmatrix}.
$$
Then $Ru$ evolves with generator $-A$. A small chemical potential grating at uniform initial temperature gives $u(0)\propto C e_1$, so its normalized charge decay is $F_{11}(s)$ for $F(s)=\exp(-sA)$. In particular
$$
-F_{11}'(0)=a=M_{11}/\chi,\qquad
b=(M_{12}-\kappa M_{11})/\sqrt{\chi h}.
$$
The physically relevant mixing can vanish even when the raw thermoelectric entry does not. Cross and heat responses below refer to the orthogonalized variables. Preparing and reading them requires static calibration. The theorem assumes that calibration and uses absolute errors in these normalized traces.

Let $D_-\le D_+$ be the eigenvalues of $A$. When distinct,
$$
F_{11}(s)=w_-e^{-D_-s}+w_+e^{-D_+s},\qquad
w_+=\frac{a-D_-}{D_+-D_-},\quad w_-=1-w_+ .
$$
Thus the charge response selects a weighted combination. At $b=0$ it is exactly $\exp(-as)$ regardless of $c$. For $a>c$ and $b\to0$ at fixed $a,c$, the slow weight is $b^2/(a-c)^2+O(b^4)$. For nonzero $b$ the limiting logarithmic slope at infinite time is $D_-$. Sending $b$ to zero first instead gives $a$. The instant of equal contributions, when the fast term dominates initially, is $\log(w_+/w_-)/(D_+-D_-)$. This distinction precedes any statistical estimation.

## 2. Sharp worst-case rates

Fix $0<d_0<d_1$ and a sampling lag $\tau>0$. Write $\mathcal A_r$ for all such symmetric matrices with
$$
d_0 I\le A\le d_1 I,\qquad r\le|b|\le2r .
$$
Consider $0<r\le r_0$ with $r_0$ sufficiently small depending on these fixed constants. For each channel observed, allow arbitrary additive errors bounded in absolute value by $\varepsilon$ at every observed time. The risk is the infimum over estimators of the largest absolute error over the matrix class and all admissible errors. Constants in $\asymp$ depend only on the fixed scales. The results hold for $0<\varepsilon\le1$.

**Theorem.** The following table gives upper and lower bounds of matching order. Upper bounds require at most the indicated samples. Lower bounds allow the full traces on $s\ge0$ in the specified channels.

| Channels | Sufficient samples | Risk for $a$ | Risk for $D_-$ |
| --- | --- | --- | --- |
| Charge | $F_{11}$ at $\tau,2\tau,3\tau$ | $\asymp\varepsilon$ | $\asymp\min(1,\varepsilon/r^2)$ |
| Charge and cross | $F_{11},F_{12}$ at $\tau,2\tau$ | $\asymp\varepsilon$ | $\asymp\min(1,\varepsilon/r)$ |
| Full symmetric response | $F$ at $\tau$ | $\asymp\varepsilon$ | $\asymp\varepsilon$ |

The charge-only bound for $a$ needs neither the scale $r$ nor nonzero mixing. The lower bounds for $D_-$ are worst-case statements. Their examples have a predominantly thermal slow mode. Interchanging the diagonals gives corresponding obstructions for a mostly thermal fast mode. No claim is made that the lower-bound examples are realizable by changing a microscopic Hubbard parameter.

### 2.1 Three charge samples control smooth spectral averages

Let $S=F(\tau)$, $\ell=e^{-\tau d_1}$ and $u_*=e^{-\tau d_0}$. Then $\ell I\le S\le u_* I$. The charge spectral measure of $S$ is a probability measure with at most two atoms in $[\ell,u_*]$. Its moments $m_j=(S^j)_{11}$ are the charge samples and $m_0=1$. The desired $a$ is the integral of $f(x)=-\log(x)/\tau$ against this measure.

Take any two possible measures, with at most four distinct nodes in their union. Interpolate $f$ on that union in Newton form, of degree at most three. A divided difference of order $j\ge1$ is bounded by $1/(j\tau\ell^j)$ by the mean-value theorem for divided differences. The sum of absolute coefficients of the associated monic product of $j$ linear factors is at most $(1+u_*)^j$. The constant term integrates identically for the two measures. Consequently,
$$
|a-\widetilde a|
\le \left(\sum_{j=1}^3\frac{(1+u_*)^j}{j\tau\ell^j}\right)
\max_{1\le j\le3}|m_j-\widetilde m_j|. \tag{1}
$$
No divided difference is estimated by subtracting noisy observations. The interpolation is only a proof of a uniform Lipschitz bound. One estimator fits any admissible matrix minimizing the largest sample discrepancy. Compactness ensures existence. The true and fitted samples differ by at most $2\varepsilon$. For the charge target one can even minimize over all two-atom probability measures on the known interval.

### 2.2 Recovering the rates

Write
$$
S=\begin{pmatrix}x&y\\y&z\end{pmatrix}.
$$
The off-diagonal entry is $b$ times the first divided difference of $\exp(-\tau D)$ at the two rates, so
$$
\tau\ell |b|\le |y|\le\tau u_* |b| . \tag{2}
$$
For charge data the three polynomial identities
$$
x=m_1,\qquad y^2=m_2-m_1^2,\qquad y^2z=m_3-2m_1m_2+m_1^3
$$
give differences $O(\varepsilon)$ in $x,y^2,y^2z$ between any two compatible fits. The sign of $y$ can be fixed positive by reflection of the second coordinate without affecting the targets. Equation (2) gives $O(\varepsilon/r)$ in $|y|$ and $O(\varepsilon/r^2)$ in $z$. Eigenvalue perturbation of symmetric matrices is Lipschitz in operator norm. The larger eigenvalue of $S$ yields $D_-$ by $f$, which is Lipschitz on the stated interval. The risk is also bounded by $d_1-d_0$.

With the cross trace, $x,y$ are measured and $(S^2)_{12}=y(x+z)$. This gives $O(\varepsilon/r)$ in $z$. For the charge target $m_3=x^3+2xy^2+zy^2$ can be computed as $x^3+xy^2+y(S^2)_{12}$, avoiding division. Hence (1) applies with an $O(\varepsilon)$ discrepancy. With all channels the first matrix is directly available. Its first three powers have entry errors $O(\varepsilon)$ for fitted matrices, which also proves the charge bound in that case.

### 2.3 Lower bounds even with all times

Choose $a>c$ separated in the interior of $[d_0,d_1]$ with room for small fixed perturbations and take $b=r$. Compare $A$ to $A'=A+\eta e_2e_2^T$ for $0<\eta\le\eta_0$ sufficiently small that both belong to the class and $c+\eta<a$. The derivative of $D_-$ with respect to $c$ is at least $1/2$ throughout, so the target changes by at least $\eta/2$.

Denote the second semigroup by $F'$. Duhamel's identity gives
$$
F'(s)-F(s)=-\eta\int_0^s F'(s-v)e_2 e_2^T F(v)\,dv .
$$
For both matrices the diagonal entries have magnitude at most $e^{-d_0s}$, and by the divided-difference argument the cross entry has magnitude at most $r s e^{-d_0s}$. Thus the respective absolute differences for channels 11, 12 and 22 are bounded by
$$
\eta e^{-d_0s}\left(r^2s^3/6,\quad rs^2/2,\quad s\right). \tag{3}
$$
Each polynomial times the exponential has finite supremum. Choose $\eta$ a small fixed multiple of $\min(1,\varepsilon/r^2)$, $\min(1,\varepsilon/r)$ or $\varepsilon$ in the three protocols, respectively. The midpoint of the observed traces is compatible with either model at every nonnegative time. At least one target error is at least $\eta/4$. Finally, perturb $a$ by a small multiple of $\varepsilon$ instead. Duhamel's identity bounds every channel difference by $|\Delta a|s e^{-d_0s}$, proving the common linear lower bound for $a$.

### 2.4 Why two equally spaced charge samples can fail even without noise

Keep $x,y$ fixed and vary $z$ over a fixed small interval in the interior of the allowed spectral window. With $y$ a suitable constant times $r$ the two resulting matrices are in the stated class for small $r$. To see this explicitly choose $x=(\ell+u_*)/2$ and $y=3\tau x r/2$. At $z=x$ the ratio $|b|/r$ tends to $3/2$ by the divided difference of $f$. Continuity allows an interval of positive width independent of $r$ near $z=x$. Both $m_1$ and $m_2$ are unchanged. However,
$$
\frac{\partial}{\partial z}\big[-\tau^{-1}(\log S)_{11}\big]
=-\frac{y^2}{\tau}\int_0^\infty
\frac{dv}{((x+v)(z+v)-y^2)^2}.
$$
This follows by diagonalizing $S$ in the scalar integral formula for the logarithm and differentiating the resolvent. Its magnitude is bounded below by a positive constant times $r^2$ by restricting $v$ to $[0,1]$. The two charge targets can thus differ at order $r^2$. The third sample removes this exact ambiguity.

## 3. Temperature exponents

For fixed temperatures $0<T_1<T_2$ define
$$
\alpha[X]=\frac{\log X(T_1)-\log X(T_2)}{\log(T_2/T_1)} .
$$
The theorem gives the same risk orders for $\alpha[a]$ and $\alpha[D_-]$, with constants also depending on the endpoint ratio. For the upper bound use Lipschitz continuity of the logarithm on $[d_0,d_1]$. For the lower bound vary only the first endpoint in the construction of Section 2.3. The logarithm changes by at least the target change divided by $d_1$. If smooth interpolation is required, multiply the perturbation by a smooth cutoff in temperature valued in $[0,1]$, equal to one at the first endpoint and zero at the second. The same indistinguishability estimate then holds throughout the interval. This concerns secant exponents. Pointwise logarithmic derivatives require extra regularity assumptions.

If particle-hole symmetry makes $b$ an odd differentiable function of doping with a nonzero linear coefficient, its magnitude is comparable to $|\delta|$ near zero. The two amplified risks then scale with $|\delta|^{-2}$ and $|\delta|^{-1}$ before saturation. Oddness alone does not imply a nonzero linear coefficient. At exact decoupling the charge trace identifies $a$ and can carry no information about $c$. The bounds quantify why comparing a late-time fitted tail at small doping to the charge ratio at half filling can be ill-conditioned even with ideal hydrodynamics.

## 4. Check on a perturbative Hubbard table

An illustrative local calculation sampled $U/t=1.5,2,2.5,3,4,5$, four target densities and twelve temperatures from $0.15t$ through $2t$. It used a self-consistent second-order self-energy on a $32^2$ momentum mesh with a 1024-point real-frequency grid, a dressed transport bubble, Hartree-renormalized compressibility and finite-difference thermal derivatives. The reduced table is included for a reproducible check of the algebra. No assertion of convergence to the microscopic answer is based on this approximation.

For its source convention take
$$
C=\begin{pmatrix}\chi_c&T\zeta\\T\zeta&T c_\mu\end{pmatrix},\qquad
M=\begin{pmatrix}\sigma_{\rm dc}&L_{12}\\L_{12}&L_{22}\end{pmatrix}.
$$
Recomputing $A$ from the stored entries gives positive eigenvalues in all 288 rows. Its fast-mode weight in a chemical-potential grating is above 0.845 on the whole grid. The following are secant exponents from $T_1/t=0.15$ to $T_2/t=0.8$ at target density 0.82.

| $U/t$ | $\alpha[a]$ | $\alpha[D_+]$ | $\alpha[D_-]$ |
| --- | ---: | ---: | ---: |
| 1.5 | 0.5581 | 0.5829 | 0.5035 |
| 4 | 0.9738 | 0.9854 | 0.7236 |
| 5 | 1.0222 | 1.0309 | 0.7008 |

These numbers are conditional on the supplied approximate matrix. The target half-filled rows have density mismatches up to 0.01014 and small residual cross terms. Those terms cannot establish physical mixing at symmetry. The set contains no data at the experimental interaction near $7.4t$. The calculation omits vertex corrections, and the theorem makes no statement about whether such corrections dominate. Consequently the table does not settle universality of the Hubbard power law. The new comparison is a protocol-dependent precision criterion, conditional on the two-mode approximation, which separates estimation of a smooth charge response from identification of an individual pole.
