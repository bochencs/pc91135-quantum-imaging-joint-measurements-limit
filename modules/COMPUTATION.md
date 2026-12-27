# Certified bounds and approximation of the common photon constant

For the variational constant of [CONSTANT](CONSTANT.md), we obtain
\[
                       0.40<t_*<0.71 .                           \tag{D1}
\]
The accompanying [interval check](../scripts/bounds.py) uses python-flint
at 120 bits. Section 5 also shows that the constant is computable
to arbitrary accuracy. That last procedure can be very expensive.

## 1. The closed parameter class

Use the notation of (C1)–(C4). Allow \(\kappa=0\) in (C1).
This enlargement leaves \(\sup E_\infty(t)\) unchanged at each
fixed \(t>0\). Indeed mix any enlarged triple with weight
\(0<\lambda<1\) of a fixed strict triple with parameter
\(\kappa_*>0\). The new \(g_\ell\) is at least \(1-\lambda\)
times the old one, by concavity and nonnegativity. Its rate
difference is the corresponding mixture of the two differences.
From the old experiment through \(h\), independently retain each
count with probability \(1-\lambda\) and add independent common
Poisson noise to match the new null rates. Under the alternative
the discrepancy in total variation is at most
\(C_t\lambda(h+1)\), by coupling the missing increments.
Thus
\[
 E_\infty^{\rm new}(t)\ge E_\infty^{\rm old}(t)
       -C_t\lambda(h+1)-C_t\sqrt{(3/4)^h/(\lambda\kappa_*)}
\]
by (C6). Take \(h=\lceil 10\log(1/\lambda)\rceil\) and let
\(\lambda\downarrow0\).

## 2. Exact minimum rate difference

Write \(w=z^{-1}\), \(s=1/3\), \(a=e^{1/2}\), \(b=e^{-5/8}\),
\(E(w)=\exp(c+2dw)\) and \(K=(\alpha_0-\alpha_1)/2\).
The physical coordinate obeys \(|E(w)|=e^x\) on the circle.
For any function analytic on a neighborhood of the closed disk,
(C1) implies
\[
                 \int f(w)\,dK=f(-s)-u f(0),\qquad u=\Delta/2.
                                                                  \tag{D2}
\]
Indeed the nonconstant moments are \((-s)^j\), and
\(\int dK=1-u\). Since \(|K|\le\rho\), testing \(E\) gives
\(a-u/b\le1\). Thus the common rate increment \(2\Delta\)
is at least
\[
                      D=4(a-1)b>1.388 .                          \tag{D3}
\]

In the closed class equality holds for precisely one triple. Set
\[
 P_{-s}(w)=\frac{1-s^2}{|1+sw|^2},\qquad
 M_*(w)=aP_{-s}(w)-(a-1).
\]
The density \(M_*\) is positive because \(P_{-s}\ge1/2\) and
\(a<2\). Take
\[
  d\rho=e^{-x}M_*\,d\sigma,\qquad
  d\alpha_0=-d\alpha_1=dK=M_* E(w)^{-1}d\sigma.                   \tag{D4}
\]
The Poisson kernel integrates \(f/E\) at \(-s\), giving (D2)
and equality in (D3). Conversely equality forces
\(E\,dK=e^x d\rho\) and \(d\alpha_0=-d\alpha_1=dK\) by equality
in the modulus bounds. Formula (D2) applied to \(Ef\) determines
all moments of this positive measure. These are those of \(M_*\).
We do not assume that the smallest possible increment gives the
largest testing error.

## 3. A uniform upper test

For an arbitrary triple write \(dM=e^x d\rho\), a probability.
Let \(v=u/b-(a-1)\ge0\) and \(m_1=\int w\,dM\), real by conjugation
symmetry. For every real \(h\), the modulus constraint and (D2) give
\[
  1+2h m_1+h^2=\int |1+hw|^2dM\ \ge\
  \operatorname{Re}\int (1+hw)^2 E\,dK
             =1-v-2ha/3+h^2a/9 .
\]
The discriminant bound gives, with \(H=1-a/9>0\),
\[
                 |m_1+a/3|\le y,\qquad y=\sqrt{Hv}.             \tag{D5}
\]
Use the identity \(x=3d|1+sw|^2\). In (C2) take trial functions
\[
               A(w)=e^{dw}(1+sw)^{-\ell}F(w)
\]
with \(F\) a real-coefficient polynomial with constant one.
Uniform Taylor approximation permits these trials. The first
term in the transformed objective for the rate is
\(2b3^\ell\int |F|^2dM\). The second has absolute value bounded
by the same quantity. For \(\ell>0\) one may also replace
\(\alpha_0\) by \(\alpha_1\) for the alternative rate. Indeed
in (D2) the function \(x^\ell w^\ell A(w)^2\) is analytic in
\(w\), vanishes at \(-s\) and takes value \(d^\ell\) at zero.
Its contribution from changing the measure is exactly \(2\Delta\).
Taking \(F=1-m_1w\) yields
\[
 r_{00}\le4b(1-m_1^2),\qquad
 r_{\ell1}\le 4b3^\ell(1-m_1^2)\quad(\ell\ge2).
\]
Independently thin the counts by the factor
\(D/(2\Delta)=1/(1+v/(a-1))\). By (D5) the thinned null rate at
zero is at most
\[
       \frac{4b(1-(a/3-y)_+^2)}{1+v/(a-1)}\le1.75 .
\]
For \(0\le y\le a/3\), subtract the numerator from 1.75 times the
denominator with \(v=y^2/H\). The resulting quadratic has positive leading coefficient
and negative discriminant, as checked in bounds.py. For larger \(y\)
the numerator is constant. The thinned null rate in each copy
at \(\ell=2\) is at most \(9\cdot1.75-D\). Thus the aggregate rate
in these two copies is less than 28.73.

By adding common noise at the two orders we can use the fixed
null rates \(1.75,28.73\). The alternative rates are then larger by
\(D,2D\), respectively. Denote the resulting counts by \(X,Y\).
At \(t=0.71\) decide zero with probability
\[
                \min(1,\max(0,(3170-633X-100Y)/100)).
\]
The rule is decreasing in both counts for decision zero.
Replacing \(D\) by \(1.388\) in the alternative gives an upper
bound on its error. The acceptance rule vanishes for \(X\ge6\)
or \(Y\ge32\). The finite sums in bounds.py give the two errors
below \(0.33325\) and \(0.33301\), respectively. These inequalities
are strict and continuous in \(t\), proving the upper bound of (D1).

## 4. A lower bound from the minimum-increment triple

For (D4) the transformed objective in §3 is
\[
 2b3^\ell\int \left(|F|^2+
        \operatorname{Re}\left[\left(\frac{w+s}{1+sw}\right)^\ell
                                     F^2\right]\right) M_*\,d\sigma.
                                                                  \tag{D6}
\]
The trial substitution and its inverse are analytic on a
neighborhood of the closed disk with constant one, so the infimum
is unchanged. For \(\ell=0\) the integrand in parentheses is
\(2(\operatorname{Re}F)^2\). Its least integral is
\(2/\int M_*^{-1}d\sigma\) by Cauchy–Schwarz and approximation
of the continuous even function proportional to \(M_*^{-1}\)
by real cosine polynomials of mean one. For positive \(\ell\)
the second term integrates to \(-(a-1)3^{-\ell}\), by evaluation
at \(-s\) and zero.

Put
\[
 A_0=1+(1-2a)s^2,\quad R=\sqrt{A_0^2-4(a-1)^2s^2},\qquad
 C_0=(A_0+R)/2,\quad J=\frac{a(1-s^2)/R-1}{a-1}.
\]
Here \(J=\int M_*^{-1}d\sigma\), using the elementary integral of
\(1/(A_0-2(a-1)s\cos\theta)\), which equals \(1/R\) with normalized
angular measure. This follows also from the geometric series in
the factorization
\[
   M_* = C_0\left|\frac{1-(a-1)sw/C_0}{1+sw}\right|^2 .
\]
The squared norm of \(F\) against \(M_*\) therefore has minimum
\(C_0\). The analytic factor multiplying \(F\) has constant one
and an analytic reciprocal on the closed disk. It follows that
\[
          r_{00}=4b/J,\qquad
          r_{\ell0}=2b(3^\ell C_0-a+1)\quad(\ell>0).              \tag{D7}
\]

Use prior probabilities \(0.47,0.53\) and \(t=0.4\). For the
counts at absolute orders \(0,2,4\), aggregate the two copies at
each positive order. Conditional splitting is fair under either
law, so this loses no information. Write \(p,q\) for the two
likelihoods of a given triple multiplied by their respective
prior probabilities. For all remaining orders the sum of squared
root differences of the rates through any cutoff is at most
\[
        S=\frac{D^2}{4b(C_0-(a-1)/729)}\frac{9}{8\cdot729}.
\]
Indeed each copy costs at most \(D^2/(4r_{\ell0})\) by (D7).
The remaining laws \(P,Q\) have affinity at least
\(\exp(-tS/2)\). Consequently the contribution to Bayes error
from this triple is at least
\[
    \sum \min(pP,qQ)\ \ge\
           \frac{p+q-\sqrt{(p-q)^2+4pq(1-\exp(-tS))}}2 .
\]
This is Cauchy–Schwarz on the sum of absolute differences after
factoring them into sums and differences of square roots.
The finite sum over \(0\le X<10,\ 0\le Y<20,\ 0\le Z<100\)
in bounds.py is greater than \(0.3334262\). Omitted triples
have nonnegative contributions. This proves the lower bound
uniformly through all cutoffs at least four, also for times
slightly above \(0.4\) by continuity. Section 1 transfers this
bound to the original class.

## 5. Approximation to arbitrary accuracy

For a fixed positive rational \(t\), write \(R(t)=\sup E_\infty(t)\)
over the closed class of §1. The following two finite approximation
procedures provide arbitrarily close upper and lower bounds.

For upper bounds, impose the moment conditions in stages, retaining
Fourier moments through order \(4j+4\) at stage \(j\). Use the
linear conjugation and difference constraints of (C1) through this
order. Impose positive block Toeplitz moment matrices for the two
matrix-valued measures
\[
                 \begin{pmatrix}\rho&\alpha_i\\
                       \overline{\alpha_i}&\rho\end{pmatrix}
\]
through the available order. These constraints use only rational
coefficients. Include \(\rho(1)\le1\), with \(1\) again denoting
the constant function. Approximate the normalization by
\(\left|\int\sum_{k=0}^s x^k/k!\,d\rho-1\right|\le3/(s+1)!\)
at all stages \(s\le j\). For even \(\ell\le j\) retain variables
\(0\le r_{\ell0}\le 4d^{-\ell}\), imposing the upper bounds from
(C2) for each of a nested finite list of rational trial polynomials
of degree at most \(j\) and constant one. Exhaust all such polynomials.
Set \(r_{\ell1}=r_{\ell0}+2\Delta\) exactly. The variables and
constraints form a compact rational semialgebraic set. Maximize
\(E_j(t)\) over this set with these rates.

These upper bounds decrease to \(R(t)\). Indeed any sequence of
maximizers admits a diagonal convergent subsequence. The limiting
positive Toeplitz conditions give the two nonnegative matrix-valued
measures. To see this, test each constant vector in the matrix space
and apply scalar trigonometric polynomial factorization to get
positivity on all nonnegative trigonometric polynomials. The resulting
linear functional is bounded by its mass in uniform norm. Extension
to continuous functions, the measure representation theorem and
polarization give the assertion. With a common diagonal measure the
positivity condition is exactly \(|\alpha_i|\le\rho\).
The limit satisfies normalization and all constraints of (C1)
with \(\kappa=0\). Each limiting null rate is at most its true
value by density of the trial polynomials. For a fixed cutoff,
continuity and addition of common noise bound the limit of the
maxima by the error for this triple through that cutoff. Take
the infimum over cutoffs. Conversely every triple is feasible.

For each finite maximization, cover the bounded parameter box by
a rational mesh and test intersection with the constraint set by
real quantifier elimination. The change in error from rounding
rates is bounded by \(t\) times the sum of the absolute changes
of rates, by coupling. Truncate counts using the known mean
bounds and Markov's inequality. The randomized minimax test on
the finite sample space is a linear program, with probabilities
approximable by rational intervals of arbitrarily small total
width. Thus the upper bounds can be computed to any error.

For lower bounds enumerate triples with \(\rho\) a positive even
rational trigonometric polynomial normalized by its \(e^x\)
integral, \(\alpha_0\) a trigonometric polynomial with rational
real Fourier coefficients, and
\[
       \frac{d(\alpha_1-\alpha_0)}{d\sigma}
          =-2\sum_{j\ge1}(-1/3)^j z^j+P(z^{-1})
\]
with \(P\) any rational real-coefficient polynomial. Require
a certified rational lower margin \(\kappa>0\) in (C1).
All densities here are taken relative to \(\sigma\).
The infinite sum is rational in \(z\). Strict margins can be
verified by finer meshes using derivative bounds and rational
bounds on the normalizing integral. Run the checks in parallel
over the enumeration. For each such triple the operator of the
quadratic form (C2) is a finite-band Toeplitz matrix plus a
finite Hankel part, since it uses only the first two densities.
It is bounded below by \(2\kappa4^{-\ell}I\). Approximate its
inverse column by finite rational vectors, testing the residual
in second norm. Dividing the residual by this lower bound controls
the norm error. Such vectors exist by density. This computes the
required reciprocals of diagonal inverse entries, hence \(E_h(t)\).
Subtract the bound in (C6), using the explicit bound on the sum
of squared root differences from (C3) and \(\Delta\le4\).
This gives lower bounds approaching \(E_\infty(t)\) for each triple.

These lower bounds approach \(R(t)\). By §1 it suffices to approximate
a strict triple. Smooth as in CONSTANT §3. At each fixed cutoff
the limiting error cannot decrease by (C10) and addition of common
noise. The remaining tail has the uniform bound (C6) because the
margin is preserved up to a factor two. Each smooth triple can
in turn be approximated in uniform norm of densities by the
enumerated ones. Use the prescribed positive-frequency coefficients of
the difference and approximate its remaining
part. Uniform approximation preserves a positive margin and
gives convergence of every fixed \(g_\ell\) by comparison of
the quadratic forms. This proves the claim.

Finally \(R(t)\) is nonincreasing by thinning. At every \(t<t_*\)
it exceeds \(1/3\), and at every \(t>t_*\) it is strictly below
\(1/3\). For the latter, start with a smaller time having risk
at most \(1/3\). Use the additional zero-sector counts as in
P §5. The rate difference is uniformly positive and bounded,
and both zero-sector rates are bounded by (C2). A fixed positive
improvement therefore works for every triple, even starting
with a finite-cutoff error arbitrarily close to \(1/3\).
Searching over rational times and increasing both approximations
produces arbitrarily short certified brackets around \(t_*\).
