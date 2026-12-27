# The common leading constant for the two photon budgets

This extends [POISSON](POISSON.md), cited as P by
its equation numbers. The normalization is that of P. Put
\[
 n=2m,\qquad d=3/16,\qquad c=5/8,\qquad
 a_m=\frac{d^{2m}}{4^m(m!)^2}.
\]
Both normalized photon budgets converge to the same positive
finite constant. We give a variational formula independent of \(m\).
The argument uses the angular estimates, pilot and finite Poisson
comparisons in P. It does not require convergence of the scenes
selected by the pilot.

## 1. Parameters and statement

Write \(\sigma\) for Haar probability on the circle \(|z|=1\)
and \(x(z)=c+d(z+z^{-1})\). Use a finite positive measure \(\rho\)
invariant under conjugation and two complex measures \(\alpha_i\)
satisfying \(\alpha_i(\overline E)=\overline{\alpha_i(E)}\) for
Borel sets \(E\), \(i=0,1\). Require
\[
 \int e^x\,d\rho=1,\qquad
 \rho-|\alpha_i|\ge\kappa\sigma\quad(i=0,1),\qquad
 \int z^{-j} d(\alpha_1-\alpha_0)=-2(-1/3)^j\quad(j\ge1). \tag{C1}
\]
Here \(\kappa>0\) may depend on the triple. This class is nonempty
by §2 and the regular pair in P §2. Put
\[
   \Delta=2+\int d(\alpha_1-\alpha_0).
\]
All these Fourier constraints and \(\Delta\) are real.
We have \(2-2e^{-1/4}\le\Delta\le 2+2e^{-1/4}\) since
\(\rho(1)\le e^{-1/4}\), where the argument \(1\) denotes
integration of the constant function.

For each even \(\ell\ge0\) put
\[
 \begin{split}
 g_\ell=\inf_A 2\int x^\ell
             \left(|A|^2 d\rho+
                \operatorname{Re}\big[z^{-\ell}A^2d\alpha_0\big]\right),
 \qquad A(z)=1+\sum_{r=1}^J a_r z^{-r},\quad a_r\in\mathbb R,\\
 r_{\ell0}=d^{-\ell}g_\ell,\qquad r_{\ell1}=r_{\ell0}+2\Delta .
 \end{split}                                                     \tag{C2}
\]
The infimum is over all finite degrees, including zero. By (C1)
\[
               r_{\ell0}\ge 2\kappa(4/3)^\ell,\qquad r_{00}\le4. \tag{C3}
\]
Use one copy of \(\ell=0\) and two of every positive even \(\ell\).
For \(h\ge0\), let \(E_h(t)\) be the least possible maximum of the
two errors for independent Poisson counts of means \(t r_{\ell i}\)
through \(\ell\le h\) under hypothesis \(i\). Randomization is
allowed. The finite-coordinate optimum exists by compactness of the
test functions on a countable sample space and dominated convergence.
Write \(E_\infty(t)=\inf_h E_h(t)\), retaining the dependence on
the triple implicitly. Define
\[
        t_*=\inf\{t>0:\ \sup_{\text{(C1)}} E_\infty(t)\le1/3\}.
                                                                  \tag{C4}
\]

**Theorem.**
\[
          \lim_m a_m N_{\rm J}(m)
              =\lim_m a_m N_{\rm S}(m)=t_*,\qquad 0<t_*<\infty.
                                                                  \tag{C5}
\]
Formula (C4) is a minimax characterization. We do not evaluate
its numerical value.

We record three elementary comparisons. Adding independent common
Poisson counts to both hypotheses can only increase the minimum
error. The error is continuous in finitely many means by coupling
their differences. Finally, uniformly under (C1),
\[
           0\le E_h(t)-E_\infty(t)
                        \le C\sqrt{t(3/4)^h/\kappa}.              \tag{C6}
\]
Indeed generate all later counts through any larger finite cutoff
using their null means under either hypothesis. For a pair of
Poisson means \(u,v\), the sum of the square roots of the products
of corresponding point probabilities is
\(\exp(-(\sqrt u-\sqrt v)^2/2)\) by the exponential series.
These quantities multiply. Cauchy–Schwarz bounds the total variation
by the square root of the sum of squared root differences of means.
Use (C3) and the uniform bound on \(\Delta\) and take the infimum.
In particular any fixed triple gives error tending to \(1/2\) as
\(t\downarrow0\). The zero-sector count alone gives a uniform error
below \(1/3\) for all sufficiently large \(t\) by its bounded rates
and positive rate gap. This proves the claimed range of \(t_*\).

## 2. Limits of exact pairs

Take a sequence of pairs as in P with matching weighted moments
through \(n-2\) and a fixed positive lower bound \(\delta\omega\)
on the annulus. Lift the annular part weighted by \(e^{-x}\) to
the symmetric circle measure \(\rho_{i,m}\), splitting equally
between the two points above \(x\). In particular
\(\rho_{i,m}\ge\delta e^{-1}\sigma\). Pass to a subsequence so
\[
          \rho_{i,m}\rightharpoonup\rho,\qquad
          z^n\rho_{i,m}\rightharpoonup\alpha_i.                   \tag{C7}
\]
The masses are bounded, and the low limits agree by the matched
moments and vanishing central mass. The oscillatory part of
\(\delta e^{-1}\sigma\) converges weakly to zero against continuous
tests, by trigonometric approximation. The remaining positive
measures dominate the moduli of their oscillatory limits, as is
seen by continuous tests and the dual definition of total variation.
Consequently the first two constraints in (C1) hold with
\(\kappa=\delta e^{-1}\). For \(j\ge2\) fixed, the coefficient at
\(n-j\) of the annular difference equals
\[
         -\epsilon t_{n-j}(0)
                  =-2(-1/3)^j(1+3^{-2(n-j)}).
\]
For \(j=1\) this is true up to \(O(1/m)\) by P (4).
This proves (C1). Also \(m_n(\nu_1)-m_n(\nu_0)\to\Delta\).

We will use the following limiting normalization in P (10):
\[
                          \gamma_\ell\longrightarrow d^{-\ell}
                    \quad\text{for fixed even }\ell.             \tag{C8}
\]
The factorial ratio in \(b_k^2/a_m\), \(k=m-\ell/2\), gives
\(d^{-\ell}(m!)^2/[(m-\ell/2)!(m+\ell/2)!]\).
For the distance \(D_k\), translate row and column indices of
\(U\) by \(-k\) and extend it by identity below \(-k\) on
\(\ell^2(\mathbb Z)\). These operators and their adjoints converge
strongly to the convolution with symbol \(u(z)=\exp(cz/2)\)
and its adjoint. In fact on subdiagonal \(s\ge0\) the entry
\(U_{j+s,j}\) tends to \((c/2)^s/s!\). In the Laurent coefficient
in P (2) the words with no negative powers give
\(\binom{j+s}{s}c^s\) after division by \(d^j\). For fixed \(s\)
all words containing negative powers cost \(O_s(j^{s-1})\)
after the same division, since each negative power uses two
of the \(s\) excess steps. Multiply by \(c_{j+s}/c_j\).
The common summable subdiagonal bound in P (2) proves both
strong convergences.

The distances of column zero to all strictly negative columns
converge as well. For the upper bound take any fixed finite
combination. For the lower bound near-optimal coefficient vectors
are bounded in second norm by the uniform inverse bound. Take a
weak limit on the closed affine subspace of inputs supported on
indices at most zero with entry one at zero. Strong convergence
of the adjoints gives weak convergence of their images. The
limiting distance is the infimum of \(\|uA\|_{L^2(\sigma)}\)
over negative-power polynomials with constant one. It equals one,
since \(|u|=|\bar u|\), the constant of \(\bar u A\) is one,
and \(1/\bar u\) can be approximated by its Taylor truncations.
Thus \(D_k\to1\), proving (C8).

For the finite null minimization in P (10), use trial polynomials
\[
             H_k+\sum_{r=1}^J a_r H_{k-r}
                      =z^k A+z^{-k}\bar A
\]
for fixed \(J<k\). Squaring and applying (C7) gives exactly
the objective in (C2). Hence for any fixed finite cutoff, every
subsequential limit of the P rates satisfies
\[
       R_{\ell0}^{\rm lim}\le r_{\ell0},\qquad
       R_{\ell1}^{\rm lim}-R_{\ell0}^{\rm lim}=2\Delta .          \tag{C9}
\]
Boundedness for fixed \(\ell\) follows by testing \(H_k\) and
using P (11), which also proves the second assertion. Thus
the limiting finite-sector data can simulate the corresponding
experiment in (C2) by adding common noise.

## 3. Smoothing the limiting measures

For every triple in (C1) there are triples with smooth densities
\(p,h_0,h_1\) relative to \(\sigma\), with the same \(\Delta\),
satisfying (C1) with \(\kappa/2\), and
\[
              \liminf_{\rm smoothing} g_\ell(p,h_0)
                          \ge g_\ell(\rho,\alpha_0)              \tag{C10}
\]
for each fixed even \(\ell\). The one-sided approximation
is important because larger common count rates make testing harder.

Convolve all three measures with the circle Poisson kernel
with Fourier multipliers \(s^{|j|}\), \(0<s<1,\ s\uparrow1\).
This preserves the lower bound on the positive measure minus
each modulus. Add a real constant \(o(1)\) to the first density
to restore its normalization. Add to the last density the function
\[
       \sum_{j\ge1}(1-s^j)[-2(-1/3)^j]z^j .
\]
It is smooth, tends uniformly to zero, has zero mean and restores
every prescribed Fourier coefficient of the difference. The
conjugation conditions remain true. The adjustment to the first
density changes each quadratic objective by a relative \(o(1)\)
uniformly over all trial polynomials, because before adjustment
it dominates \(2\kappa\int x^\ell |A|^2d\sigma\).

It remains to check the unadjusted convolution. For a rotation by
angle \(\phi\) change the trial function to
\(A'(z)=e^{-i\ell\phi/2}A(e^{i\phi}z)\). This absorbs the phase
multiplying \(z^{-\ell}\). The ratio
\(x(e^{i\phi}z)^\ell/x(z)^\ell\) is bounded below by a positive
function \(b_\ell(\phi)\) tending to one at zero, uniformly in \(z\).
The integrand inside the original weight is a nonnegative measure
even for complex coefficients, by \(|\alpha_0|\le\rho\).
After this lower comparison of weights, the original quadratic
form on \(A'=A_1+iA_2\), with both polynomials having real
coefficients, splits into the form for \(A_1\) and the form for
\(A_2\) with \(-\alpha_0\) in place of \(\alpha_0\). The mixed
terms integrate to zero by conjugation symmetry. The latter
form is nonnegative, and the constant of \(A_1\) is
\(\cos(\ell\phi/2)\). Thus the rotated objective is at least
\(b_\ell(\phi)\cos^2(\ell\phi/2)g_\ell(\rho,\alpha_0)\).
Averaging against the approximate identity proves (C10).

## 4. Recovery by exact finite pairs

Fix one smooth triple from §3, so \(p-|h_i|\ge\kappa/2\).
For this fixed triple and every sufficiently large \(m\), we
construct valid pairs with the matching moments of P, regularity
at least \(\kappa/8\), and
\[
                         R_{\ell i}\to r_{\ell i}
                  \quad\text{for each fixed even }\ell.          \tag{C11}
\]
Here the right side uses this smooth triple. The lower regularity
bound does not depend on the degree of smoothing.

First form trial densities for the annular measures weighted by
\(e^{-x}\), using \(w_i=h_i/p\):
\[
 p_{i,m}(z)=p(z)\frac{1-|w_i(z)|^2}{|1-w_i(z)z^{-n}|^2}
       =p+\sum_{j\ge1}
       \left(p w_i^j z^{-jn}+p\overline{w_i}^{\,j}z^{jn}\right).
                                                                  \tag{C12}
\]
They are real even functions and at least \((p-|h_i|)/2\).
The functions \(w_i\) are smooth with norm bounded by a
triple-dependent constant less than one. For any density \(f\)
write \([f]_k=\int z^k f\,d\sigma\). On \(0\le k\le n\),
\[
        [p_{i,m}]_k=[p]_k+[h_i]_{k-n}+e_{i,m,k},\qquad
                         \sum_{k=0}^n|e_{i,m,k}|=o(1).           \tag{C13}
\]
Indeed after removing the two terms shown, the remaining Fourier
coefficients use frequencies of magnitude at least \(n\) in
the fixed coefficient functions of (C12). The sum of the norms
of their second derivatives is finite, by the geometric bound
and smoothness. Integrate twice by parts and sum the tails.
The same expansion gives weak limits \(p\,d\sigma\) and
\(h_i\,d\sigma\) as in (C7), including tests at fixed
frequencies above \(n\).

Add a common constant \(o(1)\) to both densities so that the
first law after multiplication by \(e^x\) has mass one. To the
second law add the prescribed atom of mass \(\epsilon\) at zero
in the physical coordinate. For the resulting difference of
weighted moments \(u_k\), (C13) and (C1) give
\(\sum_{k=0}^{n-1}|u_k|=o(1)\). Indeed the first-band cancellation
is exact except for the term of magnitude \(2\cdot3^{-n-k}\)
from evaluation at zero. Also \(|u_k|\le C(1+3^{k-n})\)
for \(k\ge n\). Correct the second annular density before
multiplication by \(e^x\) by adding
\[
                   -u_0-2\sum_{j=1}^{n-2} u_j t_j + b t_{n-1}.
\]
Here \(t_j=\operatorname{Re} z^j\) on the circle. Choose \(b\)
to make the second total mass one. By P (4),
\[
                   b=-2u_{n-1}
                      -2\sum_{j\ge n} (I_j/I_{n-1})u_j=o(1).
\]
This correction is uniformly \(o(1)\). It preserves the limits in
(C7), and makes the annular densities at least \(\kappa/8\) for
large \(m\). Thus their pushforwards after multiplication by \(e^x\)
and addition of the atom satisfy the required hypotheses exactly.

We next show that minimizing the full polynomials in P (10)
causes no loss in (C9) for this construction. For fixed \(\ell\)
reverse the Gram matrix of the final null annular density in the
basis \(H_k,H_{k-1},\ldots,H_0\), with weight \(x^\ell\).
Here \(k=m-\ell/2\). Extend this real symmetric matrix by identity
on the rest of \(\ell^2(\mathbb N_0;\mathbb R)\) and denote it by
\(Q_m\). The column normalization at \(H_0=1\) stays unchanged.
By orthogonality, upper and lower density bounds, and \(x\ge1/4\),
the operators are uniformly bounded above and below by positive
constants for this fixed triple and \(\ell\).

The matrices converge strongly to the operator of the quadratic
form in (C2) on the real coefficient sequences. To verify this,
entrywise convergence on fixed entries follows directly from
(C7). The changes \(o(1)\) in the densities after (C12) cost
\(o(1)\) in operator norm by Chebyshev orthogonality. For a fixed
row \(r\), the entries with \(R\le s\le k\), \(R>r\), use only
Fourier moments of \(x^\ell p_{0,m}\) at the two frequencies
\(s-r\) and \(n-\ell-r-s\). Both frequencies are at least \(R-r\)
and at most \(n-(R-r)\) once \(m\) is large relative to \(R\).
The endpoint \(s=k\) can have two coincident frequencies with the
smaller normalization from \(H_0\). Formula (C13) also holds after
multiplication by \(x^\ell\) using \(x^\ell p,x^\ell h_0\).
Each frequency arises at most twice in the row. Thus its absolute
tail sum is bounded by a fixed multiple of the Fourier tails of
these two smooth functions past \(R-r-1\), plus \(o(1)\).
This yields convergence in second norm on every fixed column
and strong convergence by the uniform bound.

The inverse operators converge strongly, by the inverse difference
identity and uniform coercivity. The finite and infinite minima
at constant coefficient one are the reciprocals of the zeroth
diagonal entries of the respective inverses. This follows from
Cauchy–Schwarz in the quadratic form and testing the inverse
column after normalization. Finite trial sequences suffice in
the infinite form by density. Consequently the null minimum in
P (10) tends to \(g_\ell\). Use (C8), P (11) and the moment
limit in §2 to conclude (C11).

## 5. The extremal photon count

Let \(t_0=\liminf_m a_m N_{\rm J}(m)\), positive and finite by P §3.
Along a subsequence attaining this lower limit take the exact pairs
of §4 for any one smoothed triple. For fixed \(h\), P (12) simulates
the original joint test on that pair by the finite Poisson experiment.
By (C11) and continuity it gives
\[
                E_h(t_0)\le 1/3+C\sqrt{\theta^h/\kappa}
\]
for that smoothed triple, with \(\theta<1\) as in P §3.
The constant is independent of the degree of smoothing. For the
original triple take a further subsequence of smoothings so all
the rates through \(h\) converge. They are bounded for fixed \(h\)
by testing \(A=1\). By (C10) and the unchanged gap, these limit
rates are obtained from the original ones by adding nonnegative
common rates. Hence the same inequality holds for the original
triple. Taking \(h\to\infty\) shows \(t_0\ge t_*\).

Conversely, take any \(t\) in the set in (C4) and a fixed
\(0<\lambda<1/2\). Form the pilot cells and the exact pairs
of P (6), with regularity \(\delta=\lambda\delta_*/2\).
For each fixed \(h\), the Poisson experiments of P (10) in all
cells meeting both hypotheses, with time
\(t_m=a_m\lceil t/a_m\rceil\), have optimal maximum error at most
\[
                      1/3+C_t\sqrt{(3/4)^h/\delta}+o(1) .        \tag{C14}
\]
Indeed a sequence violating this bound by a fixed amount has
a subsequence as in §2, with \(\kappa=\delta e^{-1}\).
Pass also to convergent rates through \(h\). By (C9) their limiting
error is at most that of the triple through \(h\), bounded as
claimed by (C4) and (C6). This contradicts continuity in the
finite means.

Use P §5 with \(N=\lceil t/a_m\rceil\) and (C14) in place of (12).
The likelihood-ratio test can be taken increasing, and P (14)
adds at most \(C_t(h+1)\lambda+o(1)\) to the errors. The extra
zero-sector observations at any fixed fraction \(\eta>0\) of
this budget give a fixed error margin independent of \(\lambda,h\)
for large \(m\), as in P §5. Choose \(\lambda\) small with
\(h=\lceil3\log(1/\lambda)/|\log(3/4)|\rceil\), then \(m\) large.
The total errors including pilot failure are below \(1/3\).
This gives \(\limsup_m a_m N_{\rm S}(m)\le(1+\eta)t\).
Let \(\eta\) decrease to zero and take the infimum in (C4).
Since \(N_{\rm J}\le N_{\rm S}\), this proves (C5).
