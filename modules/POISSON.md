# Joint and separate photon counts for the unknown annulus

For OpenPhysics Commons problem PC-91135, we prove
\[
                 \lim_{m\to\infty} N_{\rm S}(m)/N_{\rm J}(m)=1 .
\]
The proof compares experiments at finite \(m\) up to errors tending to
zero. It does not require convergence of either normalized photon count
separately. In particular it does not infer a minimax statement from
the information for one prescribed pair of scenes.

## 1. Radial coordinates and polynomial columns

Let \(n=2m,\ d=3/16,\ c=5/8\), and write \(x=u^2+v^2\),
\(I=[1/4,1]=[c-2d,c+2d]\). Define
\[
 a=\frac{d^{2m}}{4^m(m!)^2},\quad
 W=e^{-x},\quad t_j=T_j((x-c)/(2d)),\quad
 H_j=2t_j\ (j>0),\qquad H_0=1 .
\]
Here \(T_j\) are first-kind Chebyshev polynomials. We use
\(\epsilon=4\,3^{-n}\) and \(t_j(0)=(-1)^j(3^j+3^{-j})/2\).
The radial probability \(\mu\) is supported in \(I\) under the null,
and has precisely mass \(\epsilon\) at zero with the rest in \(I\)
under the alternative. Put \(m_j(\mu)=\int t_j W\,d\mu\).
The moments through \(n\) are uniformly bounded.

For a joint lower bound use rotationally invariant scenes. For a
separate upper bound independently randomize each photon by a uniform
rotation before measuring. This exactly reduces every scene to its
radial law with independent uniform angles. In circular creation modes
the two amplitudes become \(\sqrt{x/2}\exp(\pm i\theta)\) by the
unitary change from Cartesian coordinates. Expanding the two power
series and averaging the angle leaves orthogonal sectors indexed by
signed occupation difference. For absolute difference \(\ell\ge0\)
use one copy if zero and two otherwise. The block is
\[
 \rho_\ell(\mu)=\int W x^\ell v_\ell(x)v_\ell(x)^*\,d\mu,\qquad
 (v_\ell)_j=c_j x^j,\qquad
 c_j=\frac{2^{-j-\ell/2}}{\sqrt{j!(j+\ell)!}},\quad j\ge0 .
 \tag{1}
\]
Use \(0^0=1\). Throughout, \(j,c_j,b_j,U_j\) refer to a single sector.

Each \(d^jH_j\) is monic with roots in \(I\). Expand
\(x^k=\sum_{j\le k} R_{kj} d^jH_j\). We have
\[
 b_j=c_jd^j,\quad U_{kj}=c_k R_{kj}/c_j,\qquad
 v_\ell(x)=\sum_{j\ge0} U_j b_j H_j(x),
 \tag{2}
\]
where \(U_j\) is column \(j\). Both \(U\) and \(U^{-1}\) have
operator norms at most \(e^{1/2}\), uniformly in \(\ell\).
Indeed \(|(R^{-1})_{kj}|\le {k\choose j}\) by the roots.
For the actual \(R\), write \(x=c+d(z+z^{-1})\) so
\(d^jR_{kj}=[z^j]x^k\). The coefficients are nonnegative. In a word
with exponent \(j\ge0\) designate \(j\) of the positive powers.
Summing over choices gives the upper bound
\({k\choose j}d^j(c+2d)^{k-j}={k\choose j}d^j\).
Multiplication by \(c_k/c_j\) gives the summable bound
\(2^{-(k-j)}/(k-j)!\) for both triangular matrices. Their inverseness
holds entrywise, hence on the Hilbert space. The series converges
uniformly on \(I\cup\{0\}\) for each sector.
In particular \(D_j=\operatorname{dist}(U_j,\operatorname{span}_{i<j} U_i)\)
lies between \(e^{-1/2}\) and \(e^{1/2}\).

Use \(G_{ij}=\int W x^\ell H_i H_j\,d\mu\), so
\(\rho_\ell=U\,\operatorname{diag}(b) G\operatorname{diag}(b) U^*\),
understood by truncation of (2). If \(\mu\ge\delta\,\omega\) on \(I\),
where \(\omega\) is the arcsine probability of this interval,
every finite matrix \(G\) satisfies
\[
                         G\ge e^{-1}\delta 4^{-\ell}1 .
 \tag{3}
\]
This follows from Chebyshev orthogonality. We call this assumption
regularity with parameter \(\delta\).

## 2. Moment matching and the pilot measurements

A fixed regular pair \(\zeta_0,\zeta_1\) in the two hypotheses exists
with identical moments up to \(n-2\), for every sufficiently large \(m\).
To see this, start with
\[
 R_0=-\epsilon\left(1+2\sum_{j=1}^{n-2} t_j(0)t_j\right).
\]
Then \(\epsilon\delta_0+e^x R_0\omega\) has those moments zero.
Write \(I_j=\int e^x t_j\,d\omega\), so that
\[
 e^x= I_0+2\sum_{j\ge1}I_j t_j,\qquad
 I_j=e^c\sum_{p\ge0}\frac{d^{j+2p}}{(j+p)!p!},\qquad
 I_{j+1}/I_j\le d/(j+1).
 \tag{4}
\]
The series also holds at zero by the Laurent expansion at \(z=-1/3\).
Set \(R=R_0+b t_{n-1}\), choosing \(b\) so
\(\sigma=\epsilon\delta_0+e^xR\omega\) has mass zero. By (4),
\(b=-2\epsilon t_{n-1}(0)+O(1/n)\). Thus
\[
 \|R\|_{L^2(\omega)}^2\longrightarrow
                 8\sum_{j\ge1}9^{-j}=1 .
\]
Cauchy–Schwarz bounds the annular variation strictly below two since
\[
 \int e^{2x}d\omega=e^{5/4}\sum_{p\ge0}
       (3/8)^{2p}/(p!)^2<3.999 .
\]
For example, sum both series through degree index 12 and bound each
remaining tail by twice its first term. Thus the positive and negative
parts of \(\sigma\) have equal mass bounded below one by a fixed amount.
Add the same remaining multiple of \(\omega\) to each and take the
positive part for \(\zeta_1\). This yields a regularity constant
\(\delta_*>0\) independent of \(m\).

For every pair with matching moments through \(n-2\), (4) and total
mass imply \(\Delta m_{n-1}=O(1/m)\), where \(\Delta\) means
alternative minus null. More generally, if all moments through \(n-1\)
have differences whose absolute sum is \(o(1)\), then
\[
 \Delta m_n\ge 2(1-e^{-1/4})-o(1).
 \tag{5}
\]
Indeed \(m_n=2\int Wt_m^2 d\mu-m_0\), and the alternative's atom
alone contributes at least one to that integral.

There is a pilot using \(o(a^{-1})\) separate photons estimating the
moments through \(n-1\) with sum of absolute errors tending to zero
in probability uniformly. A polynomial \(p=\sum_{j\le k} p_jH_j\)
is read by projecting onto the unit vector proportional to
\((U^{-1})^*\sum_{j\le k}p_j e_j/b_j\) in its sector.
The measured integral is \(\int W x^\ell p^2 d\mu\) after multiplying
by the squared norm of that vector before normalization. For bounded
coefficient norm and bounded integral, the mean absolute error with
\(M\) photons is at most \(C/(b_k\sqrt M)\) by binomial variance.

In sector zero read \(t_k^2\) and \((t_k\pm t_{k-1})^2\) for
\(1\le k\le m-1\), with the constant and \(t_1\) moments separately
from the constant and \(1\pm t_1\). Chebyshev multiplication recovers
every moment through \(n-2\) using those two base moments.
Use \(M=\lceil a^{-1}m^{-1/2}/(m-k)^2\rceil\) per measurement, treating
the base as \(k=1\). Since \(b_m=\sqrt a\) here and
\(b_{k+1}/b_k=d/(2(k+1))\), even summing the errors including all
reuses of the base moments gives \(o(1)\).
Finally read \(x t_{m-1}^2\) in sector one with
\(\lceil a^{-1}m^{-1/2}\rceil\) photons. Its \(b_{m-1}^2/a=2m/d^2\).
Using \(x=c+2dt_1\) recovers \(m_{n-1}\) with coefficient \(d/2\).
All required integrals are uniformly bounded, including the atom.

Round each estimate to a mesh \(m^{-3}\) after clipping to a common
bounded interval. Choose a deterministic radius \(r_m\downarrow0\)
with true moment vector in the closed one-norm ball around the rounded
estimate except with probability \(o(1)\) uniformly, by the preceding
expectation bound. Call the set of admissible scenes in such a ball
a cell. These finitely many possible cells are compact for weak
convergence. If both hypotheses occur in a cell, choose \(\mu_0\)
maximizing \(m_n\) in the null and \(\mu_1\) minimizing \(m_n\)
in the alternative.

Fix \(0<\lambda<1/2\) and write
\(\tau_i=(1-\lambda)\mu_i+\lambda\zeta_i\).
There is an exact pair \(\nu_i\) in the two hypotheses with
matching moments through \(n-2\), regularity \(\delta=\lambda\delta_*/2\),
\(\nu_1=\tau_1\) and
\[
                    \nu_0=\tau_0+ e^x R'\omega,\qquad
                    \|R'\|_{\infty,I}=o(1).
 \tag{6}
\]
To prove this take \(R'=u_0+2\sum_{j=1}^{n-2}u_jt_j+b't_{n-1}\),
\(u_j=m_j(\tau_1)-m_j(\tau_0)\). Their absolute sum through \(n-1\)
is \(o(1)\). Set \(b'\) for zero added mass. By (4) applied to
\(\tau_1-\tau_0\), \(b'=2u_{n-1}+O(1/m)=o(1)\).
Here and above, the tail after \(n-1\) is controlled using
\(|u_j|\le C(1+3^{j-n})\) and the factorial ratio in (4).
All these estimates are uniform over the cells for fixed \(\lambda\).

## 3. A uniform bound on all omitted angular sectors

Use the distance \(D(A,B)=\inf\|X-Y\|_2\) between positive trace-class
operators, over Hilbert–Schmidt factors \(XX^*=A,YY^*=B\) on a common
enlarged domain. Equivalently these are purifying vectors with their
Hilbert space distance. Factors of the same operator differ by an
isometry on their ancillary supports, extendible to a unitary after
adding unused dimensions. This gives the triangle inequality.
Squared bounds add on direct sums. Normalized states at distance
\(D\) have trace distance at most \(D\), by purification, and their
\(N\)-fold products have distance at most \(\sqrt{N}D\) by taking phases
for nonnegative inner product and tensoring the purifications.

For two regular scenes with parameter \(\delta\), in any sector,
\[
 D(\rho_\ell,\rho_\ell')^2
 \le C\delta^{-1}4^\ell \sum_{0\le i\le j} b_j^2|\Delta G_{ij}|^2 .
 \tag{7}
\]
To prove this first truncate (2). Set \(B=\operatorname{diag}(b)\)
and \(S=BGB\), and interpolate the two \(S\)'s linearly.
Along the segment \(S\ge e^{-1}\delta4^{-\ell} B^2\).
In an eigenbasis of \(S\) the derivative of its positive square root
has entries \(\dot S_{ij}/(\sqrt{s_i}+\sqrt{s_j})\).
Its squared Hilbert–Schmidt norm is bounded by the quadratic form on
\(\dot S\) of the inverse of left plus right multiplication by \(S\).
In this last bound substitute the displayed lower matrix bound for
\(S\), using order reversal of the inverse on the matrix Hilbert space.
This yields the summands
\(e\delta^{-1}4^\ell b_i^2 b_j^2|\Delta G_{ij}|^2/(b_i^2+b_j^2)\)
in the original basis. Integrate and left multiply by \(U\), which
is bounded. Truncations converge in factor distance by (2), using the
integral in (1) as the factorization with domain \(L^2(\mu)\).

Now suppose the low moments match through \(n-2\). Write
\[
 w=\ell+2j-n,\qquad z=\ell+i+j-n=w-(j-i).
\]
Only \(z\ge-1\) contributes. The factorial comparison
\(j!(j+\ell)!\ge (m!)^2 m^w\) follows by bounding each factorial
relative to \(m!\), on either side of \(m\). Thus
\[
 b_j^2/a\le d^{-\ell}(d/(2m))^w .
\]
For \(z=-1\) the sole contributing moment is \(m_{n-1}\), with
multiplier at most \(2d^\ell\). This gives
\(|\Delta G_{ij}|\le C d^\ell/m\).
For \(z\ge0\), set \(r=1/100,\ L=1+(c/d)r+r^2\). Then
\[
 |\Delta G_{ij}|\le C d^\ell L^\ell (3/r)^z .
 \tag{8}
\]
Indeed expand \(x^\ell H_iH_j\) in Laurent powers as in (2).
Reading from the top power down, the coefficients come from
\(d^\ell(1+(c/d)y+y^2)^\ell\) times at most two factors
\(1+y^{2k}\), one for each positive index \(k=i,j\).
They are nonnegative, and only the first \(z+2\) coefficients matter.
Their sum is bounded by \(4d^\ell L^\ell r^{-(z+1)}\), and
the corresponding moments are bounded by \(C3^z\) in absolute value.
The conversion of positive Laurent powers to \(t_j\) costs at most two.

For fixed \(\ell,w\), there is at most one \(j\), and at most
\(w+2\) choices of \(i\). The terms \(w=-1\) therefore cost
\(O((4d)^\ell/m)\) in the sum on the right of (7) divided by \(a\),
apart from the common \(C/\delta\). The terms \(w\ge1\) together cost
\(O(\theta^\ell/m)\), where \(\theta=4d L^2<1\), by summing
\(\sum_{w\ge1}(w+2)(C/m)^w\) for large \(m\).
For \(w=0\) the off-diagonal cost is \(O((4d)^\ell/m^2)\).
The diagonal costs \(O(\theta^\ell)\). It occurs only when \(\ell\)
is even, and then at \(k=(n-\ell)/2\). In particular
\[
 \sum_{\text{sectors except even } \ell\le h}
 D(\rho_\ell(\nu_0),\rho_\ell(\nu_1))^2
             \le C a\,\delta^{-1}(\theta^h+1/m)
 \tag{9}
\]
for any cutoff \(h\), counting sector multiplicities.

Taking all terms for the regular pair \(\zeta_i\) gives
\(D^2\le C a\), hence \(N_{\rm J}\ge c_0/a\) for some \(c_0>0\).
The separate measurement of \(t_m^2\) in sector zero from §2 gives
\(N_{\rm S}\le C_0/a\) by its constant gap and variance bound.
This also proves the orders in the problem without relying on an
unverified joint converse.

## 4. The remaining quantum experiment

Keep all even sectors with \(\ell\le h\), counting signs, for fixed
\(h\) and fixed \(\lambda\). Below \(o(1)\) is uniform over the cells,
with constants allowed to depend on these fixed choices.
Write \(k=m-\ell/2\), which is positive for large \(m\).
Let \(q=H_k+\sum_{i<k}v_i H_i\) minimize
\(\int W x^\ell q^2 d\nu_0\), and define
\[
 g_i=\int W x^\ell q^2 d\nu_i,\quad
 \gamma_\ell=b_k^2 D_k^2/a,\qquad
 R_{\ell i}=\gamma_\ell g_i\quad (i=0,1).
 \tag{10}
\]
Here \(i\) denotes the hypothesis, and \(q\) depends on sector and cell.
By (3) the vector \(v\) has bounded Euclidean norm since \(H_k\)
itself has bounded integral of its square in (10).
Moreover \(\gamma_\ell\le e\,d^{-\ell}\) by the factorial estimate.
Laurent expansion, the low moment equalities and \(\Delta m_{n-1}=O(1/m)\)
give
\[
      g_1-g_0=2d^\ell\Delta m_n+O_{\lambda,h}(1/m).
 \tag{11}
\]
Indeed the monic top Laurent coefficient of \(q\) is one, and the
next is \(v_{k-1}\). Hence \(R_{\ell1}\ge R_{\ell0}\) for large \(m\).
In the zero sector \(R_{01}-R_{00}\ge b_*>0\) by (5) and
\(\gamma_0\ge e^{-1}\). Both zero-sector rates are bounded above by
a universal constant, independently of \(\lambda,h\) for sufficiently
large \(m\), by the candidate \(H_m\) for \(g_0\) and (11).

**Simulation bound.** For \(N a\le C_0\), any joint test on the exact
pair (6) can be simulated by a randomized test of independent Poisson
counts of means \(N a R_{\ell i}\) in the retained signed sectors.
The error in each probability is bounded by
\[
               C\sqrt{\theta^h/\delta}+o(1).
 \tag{12}
\]
Here \(C\) is independent of \(\lambda,h\).

For the proof replace omitted blocks by their null states, using (9).
In each retained block truncate (2) after column \(k\). This costs
\(O_h(b_k/m)\) in factor distance since
\(b_{k+s}/b_k\le(C_h/m)^s\) and
\(\|H_{k+s}\|_{L^2(Wx^\ell\nu_i)}\le C_h 3^s\), including the atom.
For the remaining polynomial vector write
\[
      \sum_{j\le k} U_j b_j H_j
       = L H_{<k}+b_k U_k q,\qquad
      L=U_{<k}B_{<k}-b_k U_k v^* .
\]
Let \(G=G_{<k,<k}\), the common lower Gram matrix.
The cross column \(r_i=\int W x^\ell H_{<k} q\,d\nu_i\)
is zero under the null. Under the alternative only the last entry
can be nonzero, and its magnitude is \(O_h(1/m)\) by the moment of
degree \(n-1\). Set \(y_i=G^{-1/2}r_i\).
An exact horizontal factor of the truncated block is
\[
 \left[ F+b_k U_k y_i^*,\
        b_k U_k\sqrt{g_i-\|y_i\|^2} \right],\qquad F=L G^{1/2}.
\]
By (3), replacing this by \([F,b_k U_k\sqrt{g_i}]\) costs
\(O_{\lambda,h}(b_k/m)\) in Hilbert–Schmidt norm.

Let \(P\) be the orthogonal projection on the span of the older columns
\(U_{<k}\). In this last factor we may replace the last column by
\(b_k(1-P)U_k\sqrt{g_i}\) with the same order of **factor distance**.
Here the freedom to rotate the ancillary columns is essential.
Indeed solve
\[
   U_{<k}B_{<k}G^{1/2}z=b_k P U_k\sqrt{g_i}.
\]
The inverse on this range has norm at most
\(C_{\lambda,h}/b_{k-1}\), so \(\|z\|\le C_{\lambda,h}/m\).
Also \(Fz=b_k P U_k\sqrt{g_i}+O_{\lambda,h}(b_k/m)\):
the correction has norm at most
\(C b_k\|G^{1/2}v\|\|z\|\), with \(\|G^{1/2}v\|\) bounded by
the triangle inequality applied to \(q-H_k\).
Right multiply the factor by the exponential of the skew matrix
with top right block \(-z\), bottom left block \(z^*\), and zero
diagonal blocks. The first-order change subtracts \(Fz\) from the
last column and changes the others by \(O_{\lambda,h}(b_k/m)\)
in Hilbert–Schmidt norm. All higher terms together cost that same
order, since the whole first-order change has norm \(O_{\lambda,h}(b_k)\)
and the generator has norm \(O_{\lambda,h}(1/m)\).

Thus up to the stated factor error we have a common positive operator
\(A\), from all \(FF^*\) and the omitted blocks, plus the positive sum
\[
              \sum_{\text{retained}} a R_{\ell i}\,|u_\ell\rangle
                          \langle u_\ell|,\qquad
              u_\ell=(1-P)U_k/D_k .
\]
The signs of the angular indices specify distinct copies.
The trace \(s_i\) of this sum **including** \(A\) is \(1+o(1)\) by
the factor error. Normalizing costs at most twice the original
distance to the true state by the reverse triangle inequality.
The normalized state has a classical preparation. A rare label has
probability \(aR_{\ell i}/s_i\), and the complementary label prepares
\(A/\operatorname{tr}A\). In \(N\) copies the counts suffice to simulate
all labels by a uniform ordering, independent of the hypothesis.
For a categorical draw with total rare probability \(p\), replacing its
rare indicators by independent Poisson variables of the same means
costs \(O(p^2)\) in total variation by considering totals zero, one
and higher. The summed error is \(O_{\lambda,h}(Na^2)=o(1)\).
Removing \(1/s_i\) from the means costs \(o(1)\) by Poisson coupling.
The tensor distance bound following (7)'s introductory definition
and (9) now give (12).

## 5. Separate measurements, monotonicity and the exact error target

Work in a cell meeting both hypotheses. The following one-photon
measurement reads (10) with the same factor \(D_k^2\) as in the
simulation. In each retained sector modify \(u_\ell\) by a vector
\(z\) in the span of \(U_{<k}\) satisfying
\[
          \langle z,U_j\rangle=b_k D_k v_j/b_j,\qquad j<k .
\]
The lower bound on singular values from (2) gives a solution with
\(\|z\|\le C_{\lambda,h}/m\). Project onto the normalization of
\(u_\ell+z\), and take a common complementary outcome for all
unselected events. Under any radial law \(\xi\) supported on \(I\)
and zero with central mass at most \(\epsilon\), its probability is
\[
             a\gamma_\ell\int W x^\ell q^2 d\xi+o(a)
 \tag{13}
\]
provided the integral is uniformly bounded. Indeed, before normalization
the scalar amplitude through \(j<k\) is exactly \(b_kD_k(q-H_k)\).
Column \(k\) contributes \(b_k(D_k+O_{\lambda,h}(1/m))H_k\).
The higher columns cost \(O_h(b_k/m)\) in weighted \(L^2\) as in §4.
Normalization changes the amplitude by a relative \(O_{\lambda,h}(1/m^2)\).

Given the actual scene \(\mu\), independently replace a photon with
probability \(\lambda\) by the **known** null law \(\zeta_0\).
This only requires sampling from known classical measurement probabilities.
Write \(\xi=(1-\lambda)\mu+\lambda\zeta_0\).
Let \(R_\ell(\xi)=\gamma_\ell\int W x^\ell q^2d\xi\).
On the event of correct pilot coverage the rates satisfy
\[
 \begin{array}{ll}
 R_\ell(\xi)\le R_{\ell0}+o(1) &\text{under the null},\\
 R_\ell(\xi)\ge R_{\ell1}-C\lambda-o(1) &\text{under the alternative}.
 \end{array}
 \tag{14}
\]
Here \(C\) is absolute. To check this, first compare \(\mu\) to the
chosen extremal \(\mu_i\) of its own hypothesis. On expanding
\(x^\ell q^2\) its Chebyshev coefficients are bounded by
\(C_{\lambda,h}\) individually, independently of \(m\).
Indeed the Laurent coefficient vector of \(q\) has bounded two-norm.
Every convolution coefficient of its square is bounded by
Cauchy–Schwarz. The nonnegative coefficients of \(x^\ell\) sum to one.
Thus the first \(n\) moments change the integral by \(o(1)\) in total.
The final coefficient \(2d^\ell\) is positive and the sign is favorable
by the choice of extrema. All the resulting integrals are bounded,
using the uniform bound on the final moment. The adjustment (6) costs
\(o(1)\) by the bounded \(L^2(\omega)\) norm of \(q\).
Replacing \(\zeta_1\) by \(\zeta_0\) under the alternative costs at
most \(C\lambda+o(1)\) in rate: apply the expansion (11) to this
matching pair with the same \(q\), and use \(\gamma_\ell d^\ell\le e\).
This proves (14) and the condition for (13).

Take \(N=N_{\rm J}(m)\), so \(c_0\le Na\le C_0\). By (12) the
two Poisson laws admit a test with both errors at most
\(1/3+C\sqrt{\theta^h/\delta}+o(1)\).
Use an increasing test with these bounds. In fact a likelihood ratio
threshold with randomization at equality maximizes alternative power
at a prescribed null error by ordering the likelihood ratios.
It is increasing in all counts by (11), with positive null rates
by (3). For \(N\) new separate photons use (13) and this same test.
Their counts differ from independent Poisson counts of means
\(NaR_\ell(\xi)\) by \(o(1)\) in total variation as in §4.
By coupling Poisson increments, monotonicity and (14), both conditional
errors are bounded by
\[
            1/3+ C\sqrt{\theta^h/\delta}
                  +C(h+1)\lambda+o(1).
 \tag{15}
\]
The bound holds for every scene in this cell. For cells meeting only
one hypothesis report that hypothesis, and use any answer on empty
cells.

Here is why (15) suffices for the precise target \(1/3\).
Fix a budget fraction \(\eta>0\). Use
\(\lceil\eta N\rceil\) further independent photons with the same
measurement and replacement. In the Poisson model consider the event
that the zero sector gives at least \(K\) rare counts. Write
\(p_i\) for its probabilities at the two reference means
\(\lceil\eta N\rceil a R_{0i}\).
By (10)–(11) the means are bounded above and separated by a fixed
positive gap depending only on \(\eta\), uniformly in the cells for
large \(m\). Therefore choose a fixed \(K\) with
\(p_0\le p_1/100\) and \(p_1\ge p_*(\eta)>0\).
Indeed the null to alternative ratio at any count \(k\ge K\)
is bounded by \(e^M(1-b/M)^K\) for an upper bound \(M\) and gap
\(b>0\). The alternative tail at mean \(b\) is positive.

Change an answer of one to zero with probability \(p_1/12\),
independently. Then override the answer to one on the extra event.
For the reference laws, at initial errors \(1/3\), the resulting
errors are bounded respectively by
\[
             (1-p_1/12)/3+p_0,\qquad
             (1-p_1)(1/3+p_1/12).
\]
Both are at most \(1/3-p_*/100\). Use the same postprocessing on
the actual data. The initial errors have the extra terms in (15)
and the extra event has one-sided errors \(O_\eta(\lambda)+o(1)\)
by (13)–(14). Conditional independence given the pilot holds for
each fixed scene. These errors and the pilot failure probability add
to the displayed bounds.

Finally take \(\lambda\) small and
\(h=\lceil 3\log(1/\lambda)/|\log\theta|\rceil\).
Since \(\delta=\lambda\delta_*/2\), the two constant errors in (15)
and \(O_\eta(\lambda)\) can be made smaller in sum than \(p_*/200\).
Keep these choices fixed, then take \(m\) large. This gives both
worst-case errors below \(1/3\). The strategy uses only a pilot,
classical choices based on its outcome, and one-photon measurements.
The pilot costs \(o(N)\), so
\(N_{\rm S}\le(1+\eta)N_{\rm J}+o(N_{\rm J})\).
The reverse inequality \(N_{\rm J}\le N_{\rm S}\) is immediate.
Letting \(\eta\) decrease to zero proves the claim.

## Relation to the proposal

The proposal by Xinglang Zhang and Zhiqing Cui, issue 9920,
fixed revision46513092eaea953b224a58a94171,
[problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9920) §§4–12, gives
the angular decomposition, a Chebyshev projection and the order
bounds using angular factor estimates. Sections 1 and 3 here use
the same basic ideas. We need both directions of the triangular
change and a bound isolating every surviving sector for a family
of exact matches. The cell construction uses a different normalized
pair. The main additional steps are the conditional least favorable
pair, removal of the old-column component of each rare amplitude,
the matching separate readout and the uniform test in §§4–5.
No asymptotic testing result for known scenes is assumed.
