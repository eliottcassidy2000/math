"""Five-root and quintic reciprocity checks for global rational-trace models."""
from itertools import product
from math import gcd, isqrt


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def root_count(p, numerator, denominator):
    return sum((denominator*(x**5-5*x**3+5*x)-numerator) % p == 0 for x in range(p))


def residue(t, d, p):
    z = (t+d)*pow(t-d, -1, p) % p
    return pow(z, (p-1)//5, p)


def combine(a, m, b, n):
    require(gcd(m, n) == 1, "coprime CRT inputs")
    return a + m*((b-a)*pow(m, -1, n) % n)


def main():
    ps = (11, 211)
    ds = (4, 65)
    require([root_count(p, 3, 1) for p in ps] == [0, 5], "golden root counts")
    require([root_count(p, 63, 29) for p in ps] == [3, 0], "colliding Dickson root counts")
    require([residue(11,d,p) for p,d in zip(ps,ds)] == [1,107], "Kummer tests")
    patterns = []
    for p, d in zip(ps,ds):
        require(d*d % p == 5, "square root in the chosen embedding")
        choices = {}
        for z in range(2,p):
            x = pow(z,(p-1)//5,p)
            choices[x] = d*(z+1)*pow(z-1,-1,p) % p
        require(len(choices)==5, "every oriented fifth root represented")
        patterns.append(choices)
    for x,y in product(*patterns):
        t = combine(patterns[0][x],ps[0],patterns[1][y],ps[1])
        t = combine(t,ps[0]*ps[1],11,29**2)
        require((t*t-5)%29==0 and (t*t-5)%29**2!=0, "auxiliary ramification")
        require(tuple(residue(t,d,p) for p,d in zip(ps,ds))==(x,y), "interpolated exponents")
        for p,d,xi in zip(ps,ds,(x,y)):
            z = (t+d)*pow(t-d, -1, p) % p
            require(sum(pow(w,5,p)==z for w in range(p))==(5 if xi==1 else 0),
                    "independent Kummer root census")
            count = (3 if z in (1,p-1) else 5) if xi==1 else 0
            require(root_count(p, 2*(t*t+5), t*t-5)==count,
                    "Dickson root census, including branch collisions")
    integral_traces = [(t,2+20//(t*t-5)) for t in range(3,6) if 20%(t*t-5)==0]
    require(integral_traces == [(3,7),(5,3)] and 6**2-5>20, "integral traces")
    # Check the excluded progression by trial division and Fibonacci doubling.
    def fib(n,p):
        if n==0:
            return 0,1
        a,b = fib(n//2,p)
        c,d = a*(2*b-a)%p,(a*a+b*b)%p
        return (d,(c+d)%p) if n%2 else (c,d)
    hits = []
    for j in range(1,14):
        p = 7840*j+1
        if all(p%q for q in range(2,isqrt(p)+1)) and fib((p-1)//5,p)[0]==0:
            hits.append(p)
    require(hits==[101921], "first split prime in the excluded progression")
    print("Opposite splits at 11 and 211; all 25 ordered exponents interpolated and root-checked.")


if __name__ == "__main__":
    main()
