"""Exact scalar controls for the two-scale Local Hopf estimate."""
from fractions import Fraction as Q

tests = 0
for k in range(1, 17):
    rho = Q(1, 2**k)
    lam = rho**2
    # F = (lam*w*w)/2+s*rho*w+s*s/2+s*s*x*x
    #     +s**3*(1-lam**(-9/2)*x), on the local patch |x|<=lam.
    # A smooth cutoff in x/lam, equal to 1 near zero, makes
    # the third coefficient globally O(lam^(-7/2)) without
    # changing these local square completions.
    A = rho**(-9)
    for ratio in (Q(1, 2), Q(1), Q(3), Q(4), Q(5), Q(8)):
        s = ratio * lam**9
        w_star = -s/rho
        x_star = A*s/2
        assert abs(w_star) < 1 and abs(x_star) < lam/2
        target = s**3-A**2*s**4/4
        assert target == s**3*(1-ratio/4)
        assert (target > 0) == (ratio < 4)
        assert (target < 0) == (ratio > 4)
        for dw, dx in ((0, 0), (Q(1, 3), -lam/8), (-Q(1, 2), lam/4)):
            w, x = w_star+dw, x_star+dx
            F = lam*w*w/2+s*rho*w+s*s/2+s*s*x*x+s**3*(1-A*x)
            assert F == target+lam*dw**2/2+s*s*dx**2
            tests += 1
print(f"{tests} rational two-stage square completions passed")
