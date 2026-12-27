"""Directed interval checks for the budget bounds in COMPUTATION.md."""
from flint import arb, ctx

ctx.prec = 120
a = arb("0.5").exp()
b = arb("-0.625").exp()
gap = 4 * (a-1) * b
s = arb(1)/3
A = 1 + (1-2*a)*s**2
root = (A**2 - 4*(a-1)**2*s**2).sqrt()
mean = (A+root)/2
inverse = (a*(1-s**2)/root-1)/(a-1)
rates = [4*b/inverse, 4*b*(9*mean-a+1), 4*b*(81*mean-a+1)]
print("Gap, aggregate rates", gap, *rates)
assert gap > arb("1.388")
assert A > 2*(a-1)*s
assert a < 2
# Polynomial in y, on 0 <= y <= a/3.
c2 = 4*b+arb("1.75")/((a-1)*(1-a/9))
c1 = -8*b*a/3
c0 = arb("1.75")-4*b*(1-a*a/9)
assert c2 > 0 and 4*c0*c2 > c1*c1
assert 2*(9*arb("1.75")-gap) < arb("28.73")


def poisson_prefix(mu, count):
    result = [(-mu).exp()]
    for k in range(1, count):
        result.append(result[-1]*mu/k)
    return result


# Count X and the sum Y of the two copies at absolute order 2.
t = arb("0.71")
for alternative in [0, 1]:
    x = poisson_prefix(t*(arb("1.75")+alternative*arb("1.388")), 6)
    y = poisson_prefix(t*(arb("28.73")+alternative*arb("2.776")), 32)
    zero = arb(0)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            zero += u*v*min(100, max(0, 3170-633*i-100*j))/100
    error = zero if alternative else 1-zero
    print("Upper test error", alternative, error)
    assert error < arb(1)/3

# Lower bound via the aggregate counts at absolute orders 0, 2 and 4.
t = arb("0.4")
tail = gap**2/(4*b*(mean-(a-1)/729))*9/(729*8)
affinity_squared = (-t*tail).exp()
prefix = [(arb("0.47"), arb("0.53"))]
for rate, multiplicity, size in zip(rates, [1, 2, 2], [10, 20, 100]):
    u = poisson_prefix(t*rate, size)
    v = poisson_prefix(t*(rate+multiplicity*gap), size)
    prefix = [(p*r, q*s) for p, q in prefix for r, s in zip(u, v)]

bayes_lower = arb(0)
for p, q in prefix:
    bayes_lower += (p+q-((p-q)**2+4*p*q*(1-affinity_squared)).sqrt())/2
print("Bayes lower bound", bayes_lower)
assert bayes_lower > arb(1)/3
