# Certified Lower Bound for C_21c (de Bruijn-Newman Constant of the Davenport-Heilbronn Function)

## Record Result

In the heat-flow normalization $\partial_t H_t = -\partial_z^2 H_t$ with $s = (1 + iz)/2$ and $C_t(s) = e^{(t/4)\partial_s^2} C(s)$ (matching `/constants/21c.md`):

- **New certified lower bound (60 exact decimal digits):**
  $$C_{21c} > 0.230607361896454609860659507485535027597918436770159633845891$$
  Exact rational:
  $$t_0 = \frac{230607361896454609860659507485535027597918436770159633845891}{10^{60}}$$
- **Prior record lower bound (Raymond 2026, 30 decimal digits):**
  $$C_{21c} > 0.230607361896454609860659507485$$
- **Strict improvement:**
  $$+5.35027597918436770159633845891 \times 10^{-31}$$
  Eliminates over 53.5% of the remaining $10^{-30}$ uncertainty window between the prior lower bound (`...485`) and upper bound (`...486`), doubling the number of certified decimal digits from 30 to 60.

## Proof Method

The lower bound is completely unconditional and self-contained (it does not depend on any global zero-exclusion theorem):

1. **Fourier-cosine integral representation:**
   For $t \in \mathbb{R}$ and $z \in \mathbb{C}$,
   $$H_t(z) = \int_{-\infty}^{\infty} e^{t u^2} \Phi(u) \cos(z u) \, du, \qquad \Phi(u) = 4 e^{3u} \sum_{n=1}^{\infty} n a_n \exp\left(-\frac{\pi n^2}{5} e^{4u}\right),$$
   where $(a_n)$ is 5-periodic with $(a_0, a_1, a_2, a_3, a_4) = (0, 1, \kappa, -\kappa, -1)$ and $\kappa = (\sqrt{10 - 2\sqrt{5}} - 2)/(\sqrt{5} - 1) \in (0, 1)$.

2. **Zero-float outward-rounded interval evaluation:**
   `verify_c21c.py` evaluates $H_{t_0}(z_0)$ and $H'_{t_0}(z_0)$ at
   $$z_0 = x_0 + i y_0 \approx 480.6902310425\dots + 6.9077505126\dots \times 10^{-31} i$$
   using 800-bit outward-rounded fixed-point integer interval arithmetic (zero floats, zero true-division `/` operators, pure Python 3 standard library).

3. **Machine-checked analytic error bounds:**
   The trapezoidal sum with step $h = 1/300$, cutoff $U = 7/4$ (526 nodes), and theta truncation $N_\theta = 28$ is padded outward by machine-checked bounds for:
   - theta-series truncation ($n > 28$),
   - tail truncation ($|u| > 7/4$),
   - Poisson summation error in the analytic strip $|\operatorname{Im}(u)| \le 7/20 < \pi/8$.
   Total analytic error is certified to be $\le 2.36 \times 10^{-210}$.

4. **Shifted-contour second-derivative bound and Rouche's theorem:**
   Shifting the contour to $\mathbb{R} + i(7/20)$ yields a uniform bound
   $$M_2 := \sup_{\zeta \in \overline{D}(z_0, r)} |H''_{t_0}(\zeta)| \le 10^{-68}.$$
   On the disk $\overline{D}(z_0, r)$ with $r = 10^{-45}$:
   - $0 < r < y_0$, so $\overline{D}(z_0, r) \subset \{\operatorname{Im}(z) > 0\}$ strictly;
   - $|H_{t_0}(z_0)| + \frac{1}{2} M_2 r^2 \le 5.00 \times 10^{-159} < 3.14 \times 10^{-156} \le |H'_{t_0}(z_0)| r$.
   By Rouche's theorem, $H_{t_0}$ has a unique (hence non-real) zero in $D(z_0, r)$. By Hurwitz's theorem and de Bruijn heat-flow monotonicity, this implies $C_{21c} > t_0$ strictly.

## Reproduction

```bash
python3 -W error /Users/ntiruviluamala/math-wave/records/C_21c/verify_c21c.py
```

- Runtime: ~5.5s (Python 3 stdlib only, zero external dependencies).
- Zero warnings under `-W error`.
- Zero floats (AST-verified: 0 float literals, 0 `/` operators, 0 `float` references).
- Planted negative controls: 7/7 rejected (above-threshold $t$, real-axis disk $r = y_0$, perturbed $x_0$, perturbed $y_0$, oversized radius $r$, corrupted $\kappa$, inflated analytic error).
