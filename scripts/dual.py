"""Exact polynomial checks and finite Poisson tests for DUAL.md."""
from flint import fmpz_poly as Poly, arb, ctx

ctx.prec = 128
scale = 10**6
unit = Poly([1])
var = Poly([0, 1])
a = arb("0.5").exp()
b = arb("-0.625").exp()
assert 4*(a-1)*b > arb("1.3889")
assert 4*b > arb("2.141")
assert 4*b < arb("2.142")

def square_modulus(p):
    # Laurent product expressed in y = w + w^-1.
    n = p.degree()
    prod = p * Poly(p.coeffs()[::-1])
    total = prod[n] * unit
    old, current = 2*unit, var
    for j in range(1,n+1):
        total += prod[n+j]*current
        old, current = current, var*current-old
    return total

def positive(p):
    # Substitute y = (j+(j+1)t)/(32(1+t)) on each subinterval.
    for j in range(-64,64):
        num = Poly([j, j+1])
        den = Poly([32,32])
        transformed = 0*unit
        power = unit
        for c in p.coeffs()[::-1]:
            transformed = transformed*num + c*power
            power *= den
        assert transformed.degree() == p.degree()
        assert min(transformed.coeffs()) > 0

def dual(order, f_tail, g, cap, intercept, slope):
    f = Poly([scale] + f_tail)
    g = Poly(g)
    lower = (3 + var)**order
    upper = (1 + 3*var)**order
    h = square_modulus(lower)
    c = cap*scale*unit - square_modulus(f)
    j = square_modulus(upper*f*f - scale*lower*g)
    k = square_modulus(scale*g)
    y = h*(c*c-k)-j
    for polynomial in (c, y, y*y-4*h*j*k):
        positive(polynomial)
    factor = 2*b*3**order*(1 if order==0 else 2)/scale
    at_root = sum(c*(-arb(1)/3)**j for j,c in enumerate(g.coeffs()))
    base = factor*(cap + 2*a*at_root - 2*(a-1)*g[0])
    linear = -2*g[0]*factor
    print(order,base,linear)
    assert base < arb(intercept) and linear < arb(slope)

dual(0,[722033,8527,-5633,-2122],
     [-2314922,1520207,159210,-70605,-32694,-7525,-1036,-101,-5],
     7431090,"1.281","4.957")
dual(2,[379126,12234,-4206,-1202],
     [-1623170,810697,506060,-23582,-69153,-28116,-6443,-887,-89],
     4711130,"14.637","62.556")
dual(4,[394706,-6708,-16617,2895],
     [-1694521,550050,263695,475399,176724,-219498,-11342,-53553,18100],
     4768840,"142.91","587.75")

def weighted_probabilities(mu):
    p = [(-sum(mu)).exp()]
    yield p[0]
    weights = (40, 9, 1)
    for n in range(1, 1200):
        p.append(sum(w*r*p[n-w] for r,w in zip(mu,weights) if w<=n)/n)
        yield p[n]

def test(time, rates, gap):
    p = weighted_probabilities([time*x for x in rates])
    q = weighted_probabilities([time*(x+i*gap) for x,i in zip(rates,[1,2,2])])
    P = Q = arb(0)
    for x,y in zip(p,q):
        if P+Q+x+y > 1:
            chance = (1-P-Q)/(x+y)
            assert 0 < chance < 1
            return Q+y*chance
        P += x
        Q += y
    raise AssertionError("count threshold out of range")

trials = 125
errors = []
for i in range(trials+1):
    lo = arb(i)/(4*trials)
    hi = arb(i+1)/(4*trials)
    if i==trials:
        rates = [arb("2.142")*k for k in (1,18,162)]
    else:
        rates = [arb("1.281")+arb("4.957")*hi,
                 arb("14.637")+arb("62.556")*hi,
                 arb("142.91")+arb("587.75")*hi]
    errors.append(test(arb("0.5"),rates,arb("1.3889")+arb("2.141")*lo))
print("Largest error",max(errors))
assert all(e < arb(1)/3 for e in errors)

