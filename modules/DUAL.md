# A uniform upper bound of one half

Use the limiting Poisson experiment of [CONSTANT](CONSTANT.md) and the notation of [COMPUTATION](COMPUTATION.md) §2. Together with its lower bound, the following estimate gives
\[
                          0.40<t_*<0.50.
\]

## 1. Three affine envelopes

Write \(D(v)=4b(a-1+v)\) with \(a=e^{1/2}, b=e^{-5/8}, s=1/3\), and set
\[
  dM=e^x d\rho,\qquad dA_i=E(w)d\alpha_i,\quad
  E(w)=e^{5/8+3w/8},\qquad B(w)=\frac{w+s}{1+sw}.
\]
Here \(w=z^{-1}\). Then \(M\) is a probability, \(|A_i|\le M\), and
\[
 \int G\,d(A_0-A_1)=2aG(-s)-2(a-1+v)G(0)
\]
for every real-coefficient polynomial \(G\), by (D2). In particular \(v\ge0\).

Aggregate counts at orders \(0,2,4\) with multiplicities \(m_\ell=1,2,2\) and denote the aggregate null rates by \(R_\ell\). The corresponding rate gaps are \(m_\ell D(v)\). Use the trial function in COMPUTATION §3 with \(F(0)=1\). Since \(x=3d|1+sw|^2\), it gives
\[
 \frac{R_\ell}{2bm_\ell3^\ell}
 \le\int |F|^2dM+\operatorname{Re}\int B^\ell F^2dA_0.
\]
The analytic moment identity above applies only to the difference of complex measures. Subtract \(G\) from the coefficient of \(A_0\) and add \(G\) against \(A_1\). The triangle inequality gives the bound
\[
 \max_{|w|=1} \left(|F|^2+|B^\ell F^2-G|+|G|\right)
       +2aG(-s)-2(a-1+v)G(0).
 \tag{1}
\]
Using the three polynomial pairs specified in [dual.py](../scripts/dual.py) yields
\[
 \begin{aligned}
 R_0&\le1.281+4.957v,\\
 R_2&\le14.637+62.556v,\\
 R_4&\le142.91+587.75v.
 \end{aligned}
 \tag{2}
\]
The elementary choice \(F=1,G=0\) also gives \(R_\ell\le 2.142 m_\ell3^\ell\).

For reproducibility, the script uses real integer polynomial numerators \(f,g\) for \(F,G\) over \(L=10^6\). The first array in each call lists the nonconstant coefficients of \(f\) starting at degree one. The second array lists all coefficients of \(g\) starting at degree zero. To certify the maximum term in (1) below \(\mathrm{cap}/L\), form
\[
 C=L\cdot\mathrm{cap}-|f|^2,\quad H=|(3+w)^\ell|^2,\quad
 J=|(3w+1)^\ell f^2-L(3+w)^\ell g|^2,\quad K=|Lg|^2.
\]
The required inequality is \(C>\sqrt{J/H}+\sqrt K\). It follows by checking positivity of \(C,Y=H(C^2-K)-J,Y^2-4HJK\).
Each is an integer polynomial in \(y=w+w^{-1}\) by the recurrence for \(w^j+w^{-j}\). On each interval \([j/32,(j+1)/32]\) in \([-2,2]\), substitute
\(y=(j+(j+1)t)/(32(1+t))\). After clearing the denominator all coefficients are strictly positive and the degree is preserved, including the test at the right endpoint. The remaining exponential constants in (1) are checked by Arb at 128 bits.

## 2. Finite positive tests

Partition \(v\in[0,1/4]\) into 125 equal intervals and use one more interval above \(1/4\). In each finite interval take upper null rates from (2) at its right endpoint. In the last interval use the elementary bounds. Add independent common Poisson noise to attain these upper null rates. The alternative is then at least as large coordinatewise as the same null plus \(m_\ell(1.3889+2.141v_{\rm left})\). This comparison preserves the needed error direction for any increasing decision rule for the alternative.

At time \(1/2\) let \(S=40X_0+9X_2+X_4\) for these three counts. For either comparison law with count means \(\mu_j\) and weights \(w_j=40,9,1\), differentiate the probability generating function. Its coefficients satisfy
\[
 p_0=e^{-\sum_j\mu_j},\qquad
 p_n=\frac1n\sum_{j:w_j\le n}w_j\mu_j p_{n-w_j}.
\]
Accumulate the two probability series until their combined sum first exceeds one. Accept the null below that count and randomize at the count so the two acceptance probabilities sum to one. The two comparison errors are equal. No tail estimate is needed since acceptance vanishes above the threshold. The largest of the 126 certified errors is below \(0.332645\). Continuity of these finitely many fixed tests in time gives a common time strictly below \(1/2\) with both errors still below \(1/3\). This proves the upper bound.
