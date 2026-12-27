"""Exact constants for the signed observation argument in ERASURE.md."""
from fractions import Fraction as F

for b, s, a in [(2, 29, F(1, 4)), (3, 38, F(3, 10)), (4, 52, None)]:
    d = b - 1
    h = 56 - s
    assert s - d*h > 0
    def p(x):
        return 56*x*(1-x)-2*d*x+d-F(h, 4)
    for x in (F(-1, 4), F(1, 7), F(2, 3)):
        for c in (-10, 0, 16, 53):
            q = c*(1-2*x)+s*x**2+(d-c+s*x)**2/h
            assert q-p(x) == (c-(56*x+d-F(h, 2)))**2/h
    if a:
        assert min(p(x) for x in [a, F(1, 2), 1-a]) > d*b
        assert a*b < 1
        assert b/(1-a)**2 < 7
        print("parts", b, "clean", s, "remainder below", a, "Gram floor", s-d*h)
    else:
        # l(0)<0.3026, l(4)<-0.038 by squaring the radicals
        assert 260 > (50-112*F(3026, 10000))**2
        assert 260+672*4 > (50+112*F(38, 1000))**2
        assert 3*F(3026, 10000)-F(38, 1000) < 1
        assert F(50,56)-F(3026,10000) > F(59,100)
        x = -F(182,1000)
        assert 56*x+1 < 0 and 3+52*x < 0
        assert 52*x*x + (3+52*x)**2/4 > 12
        assert F(59,100)+3*x > 0
        assert 5*s-10 > 4*s
        print("parts", b, "clean", s, "Gram floor", s-d*h, "five-slot union at least", 5*s-10)
assert 56*F(1,2)**2-8*F(1,2)+4-F(5,4) <= 4*(5-1)
omissions = sum(1 if k>28 else 2 if k>19 else 3 if k>5 else k-1
                for k in range(1,54))
assert omissions == 95
print("exterior tables", 53*26, "omittable in the stated pattern", omissions,
      "tested", 53*26-omissions)
