# PC-091135. Independent review of the photon comparison

I checked [POISSON](../modules/POISSON.md) against
the formal question and the [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9920). The proof gives the requested limit one. The proposal
proved bounds up to fixed factors. The proof under review retains
the surviving angular sectors at the scale of the test and uses
the estimated moments of the unknown scene.

## 1. Model and regularity

Independent classical rotations followed by a measurement give
exactly the distribution for the radially averaged scene. They can
be chosen independently even when measurements are adapted to past
data. The lower bound uses actual radial scenes. The sector matrices
are direct summands with the two signs counted separately. The
triangular inverse in (2) is bounded on the whole Hilbert space
since both products have finite sums at each entry and the matrices
are bounded. Its adjoint maps finite coefficient vectors into finite
mode vectors.

For the pair in §2 the Laurent coefficient ratio is at most
\(d/(j+1)\), also when applying the expansion at the isolated atom.
The coefficient of \(t_{n-1}\) in the signed correction equals
\(-2\epsilon t_{n-1}(0)+O(1/n)\). Its leading term must be kept
when estimating the squared norm. The limiting norm squared is
\(8\sum_{j\ge1}9^{-j}=1\). I checked the numerical bound with
rational arithmetic. A reproducible upper bound is the product
\[
 \left(\sum_{j=0}^{12}\frac{(5/4)^j}{j!}
      +2\frac{(5/4)^{13}}{13!}\right)
 \left(\sum_{j=0}^{12}\frac{(3/8)^{2j}}{(j!)^2}
      +2\frac{(3/8)^{26}}{(13!)^2}\right)
 <3.998701 .
\]
All later term ratios are below \(1/2\). Half the square root
is strictly below one, with room for the vanishing corrections
and the atom. Thus the diffuse part can have uniformly positive
weight. The exact pair construction in (6) uses the same mass
equation on an already normalized difference. Its last coefficient
is \(2u_{n-1}+O(1/m)\), so the added density is uniformly small
for fixed \(\lambda\).

## 2. Pilot and angular errors

The binomial variance bound uses the square root of the rescaling
factor since the desired integral is bounded. At \(k=m-j\) the
mean absolute error per sector-zero estimate is bounded by
\[
 C m^{1/4} j (d/2)^j (m-j)!/m! .
\]
Summing this gives \(O(m^{-3/4})\). Reusing either base moment
\(O(m)\) times is negligible by the factorial ratio. The last
estimate has error \(O(m^{-1/4})\) because
\(b_{m-1,1}^2/a=2m/d^2\). The top coefficient in
\(x t_{m-1}^2\) is exactly \(d/2\). The rounded vector's total
rounding error is \(O(m^{-2})\). Thus closed cells of radius
\(m^{-1/8}\), for instance, suffice. The sets of probability
measures are compact because the atom is isolated and the annulus
compact. The finite list of cells avoids a measurable-selection
requirement.

For (7) the square-root derivative is bounded in squared norm by
the inverse Lyapunov operator. Its inverse is order reversing on
positive definite forms, so the weighted entry bound follows even
when the eigenbases differ. Truncating the columns gives
convergence of the integral factors. The estimate for the
factorial ratio works with negative \(w\), including \(w=-1\).
In that case the factor \(2m/d\) is multiplied by \(O(m^{-2})\).
The ratio for the angular sum at \(w\ge0\) is exactly
\(961186009/1200000000<1\). The number of possible lower indices
at fixed \(\ell,w\) is at most \(w+2\), even for \(\ell>n\).
These computations give (9) with the claimed uniformity.

## 3. The retained sectors

The common lower Gram block sees degrees at most \(n-2\).
Only the last cross moment can differ from zero and its size is
\(O_h(1/m)\). The two highest powers in \(x^\ell q^2\) have
coefficients \(d^\ell\) and
\(d^\ell(2v_{k-1}+\ell c/d)\) in Laurent coordinates.
This gives (11) including its sign. The exact truncated
factor is obtained by completing a square with the common Gram
block. In replacing the last amplitude, the first-order change
from the right rotation is
\[
       [b_k U_k\sqrt{g_i}\,z^*,-Fz].
\]
The second block subtracts the unwanted projection. The first
block costs \(O_{\lambda,h}(b_k/m)\) in Hilbert–Schmidt norm.
Higher terms are bounded by the norm of this whole first
derivative times \(O(\|z\|)\), giving the same order. Using
only the norm of the factor before differentiation would lose
the necessary \(b_k\).

The common state and the rare pure states need not have orthogonal
supports. The simulation prepares them conditionally on classical
labels, then applies the given joint test. The unobserved ordering
can be sampled uniformly given the counts under either hypothesis.
The tensor error only needs the factor distance after normalizing
the entire preparation. The one-copy trace discrepancy tends to
zero. In the Poisson means this discrepancy is multiplied by
\(O_{\lambda,h}(Na)\), which is bounded.

## 4. Separate measurements and worst-case risks

Solving for \(z\) against the older columns in §5 is possible with
the stated small norm by the lower singular value in (2) and
\(b_k/b_{k-1}=O_h(1/m)\). The scalar amplitude read by the
modified projection is \(b_kD_kq\) up to the required error.
The sector projections are mutually orthogonal. The bound on each
Laurent coefficient of \(q^2\) uses the squared coefficient norm,
so small total error of moments is sufficient. The coefficient
multiplying the last moment is positive in every sector. Thus
the same two extremal scenes give the needed one-sided inequalities
in all sectors. Replacing the alternative padding by the known
null law costs \(O(\lambda)+o(1)\) per rate by (11) applied to
the padding pair and \(\gamma_\ell d^\ell\le e\).

A randomized likelihood-ratio threshold is increasing in every
count. The Poisson coupling therefore needs only the one-sided
rate estimates. The two error decreases from the additional
zero-sector observations are at least
\((1/36-1/100)p_1\) and \(p_1/4\) at the reference error
\(1/3\). The extra observations are conditionally independent
given the pilot and fixed scene. The zero-sector gap and upper
bound are independent of the mixing fraction and angular cutoff
for sufficiently large \(m\) after those choices. Take the extra
budget fraction first, then the mixing fraction and cutoff,
then the limit in \(m\). This order is essential for the exact
target. The separate experiment needs no quantum memory.

This review checks the inequalities analytically and the stated
rational bound by exact arithmetic. It does not perform minimax
optimization numerically.
