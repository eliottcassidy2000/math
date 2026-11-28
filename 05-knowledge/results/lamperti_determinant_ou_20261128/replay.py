from math import comb, cosh, exp, factorial, pi, prod, sqrt

# For det([[a,b],[c,d]])^k, direct complex-Gaussian inner products.
for k in range(1,16):
    terms = [(comb(k,j)*(-1)**j, (k-j,j,j,k-j)) for j in range(k+1)]
    norm = sum(c*c*prod(factorial(i) for i in alpha) for c,alpha in terms)
    assert norm == factorial(k)*factorial(k+1)
    weighted = {}
    for c,alpha in terms:
        for d,beta in terms:
            if alpha == beta:
                deg = sum(alpha)
                weighted[deg] = weighted.get(deg,0) + c*d*prod(factorial(i) for i in alpha)
    assert weighted == {2*k:norm}

# X_1 is exponential and X_2 is Gamma(2,1), hence the two-matrix
# tail is integral x*exp(-x-r^2/x) dx. Set x=r*exp(t/sqrt(r)).
# Computed integral / [sqrt(pi)*r^1.5*exp(-2r)], stably.
def ratio(r, N=12000):
    a,b = -12.0,12.0
    h=(b-a)/N
    def f(t):
        z=t/sqrt(r)
        return exp(2*z-2*r*(cosh(z)-1))
    return h*(f(a)+f(b)+sum((4 if i%2 else 2)*f(a+h*i) for i in range(1,N)))/(3*sqrt(pi))
last=1.0
for r in (10,100,1000):
    x=ratio(r)
    print(f"tail ratio at r={r}: {x:.8f}")
    assert abs(x-1)<last
    last=abs(x-1)
assert last < 0.001
print("15 exact determinant inner products and three integral controls passed.")
