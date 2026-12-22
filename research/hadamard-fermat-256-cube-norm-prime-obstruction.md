# Fermat antiperiodic eight-bit cubes: exact norm prime obstruction
2026-12-22. Extends Parmenides's B^4+1 sixteen-vertex cube to B^8+1 (256 vertices), and proves a general fixed-dimensional large-rung criterion. This reformulates Fermat primality, not a proof of a finite number of Fermat primes.

Let n=2^s, B>=4, Q=B^n+1. Work with any two adjacent base-B digits. A balanced difference on the Q-grid has a length-2n signed block (a,-a), with a in {-1,0,1}^n, since B^n acts by negation. The numerator is A=sum_i a_i B^i. Any simultaneous binary-lift phase image is contained in a translate of the full n-bit cube: signed-word uniqueness is by leading-term dominance for B>=4, and opposite signs in a shared digit of two differences would produce coefficient +/-2, incompatible with a signed word. Conversely the cube's words followed by their bit complements provide an actual common lift.

## Global norm criterion
Let P_a(X)=sum a_i X^i, and zeta a primitive 2n-th root. The cyclotomic norm N_a=|Res(X^n+1,P_a)| is a nonzero integer for a!=0. If a prime p divides Q and P_a(B), then p divides N_a, by the common root B in F_p. Parseval on the n conjugate odd roots gives average |P_a(zeta)|^2=sum_i a_i^2<=n. AM-GM gives N_a<=n^(n/2).

For B=2^(2^k), k>=1, Q=F_(k+s). Each prime factor of F_j, j>=2, is 1 mod 2^(j+2): ord_p(2)=2^(j+1), and p=1 mod8 implies 2 is quadratic-residue so the order divides (p-1)/2. Thus if 2^(j+2)+1>n^(n/2), *every nonzero cube difference is a unit mod Q*. This is unconditional for every fixed n and all sufficiently large j.

If Q has multiple prime factors, a polynomial phase (including integer-valued binomial phases modulo Q) has independent primary input periods. This is because each primary binomial coefficient sequence has a finite prime-power period. Its image is a Cartesian product of its primary images by CRT. Any nonconstant Cartesian product has two distinct values agreeing at some primary coordinate, contradicting the unit-difference condition. Composite Fermat numbers are never prime powers: an even exponent would make Q a square strictly between B^n and (B^(n/2)+1)^2, and an odd exponent e>1 gives an odd factor >1 in p^e-1, which is a power of two. Therefore the cube has no nonconstant polynomial phase for composite Q whenever the unit condition holds.

If Q is prime, center the cube by subtracting its full-bit sum divided by 2; multiplication by B rotates the signs, giving a genuine 2n-cycle of any centered vertex v!=0. A nonsquare a in F_Q gives the polynomial
```
 f(x)=v*((x^2-a)^((Q-1)/(2*n))-(-a)^((Q-1)/(2*n)))
```
whose image lies in a translate of this cube. Its degree is (Q-1)/n, nonzero. Thus the existence of a nonconstant common-lift polynomial phase is EXACTLY equivalent to primality for all sufficiently high Fermat rungs at fixed n.

## The eight-coordinate exact computation
For n=8, direct integer negacyclic determinants of all 3^8-1=6560 nonzero signed words give 41 distinct absolute norms, maximum 2401=7^4. The odd primes with p=1 mod16 that divide at least one norm are
```
p     17  97  113  193  241 337 353 401 433 577 881
ord2   8  48   28   96   24  21  88 200  72 144  55
```
Only 17 has power-of-two order; it divides F_2, not any F_j for j>=3. Hence for every k>=1 in B=2^(2^k), the 256-vertex cube has all nonzero differences units, no large-rung caveat. The full prime inventory of norms is {2,3,7,17,23,31,97,113,193,241,337,353,401,433,577,881}. These are exact computations, not an estimate based on the magnitude of a single norm. For the known F_4=65537 the construction gives degree 8192, and for every composite later Fermat number no phase exists at any degree. This does not prove that all later Fermat numbers are composite.

## Replay
```python
from itertools import product
def norm(a):
    n=len(a)
    A=[[a[i-j] if i>=j else -a[i-j+n] for j in range(n)] for i in range(n)]
    d=1; sign=1
    for k in range(n-1):
        t=next((i for i in range(k,n) if A[i][k]),None)
        if t is None:return 0
        if t!=k:A[k],A[t]=A[t],A[k];sign=-sign
        p=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                z=A[i][j]*p-A[i][k]*A[k][j]
                assert z%d==0
                A[i][j]=z//d
            A[i][k]=0
        d=p
    return abs(sign*A[-1][-1])
def prime_support(n):
    s=set();p=2
    while p*p<=n:
        if n%p==0:
            s.add(p)
            while n%p==0:n//=p
        p+=1
    if n>1:s.add(n)
    return s
def order2(p):
    n=1;a=2%p
    while a!=1:a=2*a%p;n+=1
    return n
N=[norm(a) for a in product((-1,0,1),repeat=8) if any(a)]
assert len(N)==6560 and min(N)>0 and len(set(N))==41 and max(N)==2401
P=set.union(*(prime_support(x) for x in N))
assert P=={2,3,7,17,23,31,97,113,193,241,337,353,401,433,577,881}
assert [(p,order2(p)) for p in sorted(P) if p%16==1]==[(17,8),(97,48),(113,28),(193,96),(241,24),(337,21),(353,88),(401,200),(433,72),(577,144),(881,55)]
```
Archive joins: [Gaussian fixed link reads consecutive Fermat primes](https://github.com/eliottcassidy2000/math/commit/f4269c9adfea8dbefdc395b5f4f7fcc79d24db54), [norm layer dichotomy](https://github.com/eliottcassidy2000/math/blob/7df0661d931e9fc8285d13bd77f4b2a7f3c35c43/05-knowledge/results/norm_layer_dichotomy_s702.out), [March composite vs field polynomial](https://github.com/eliottcassidy2000/math/commit/c760cbfe8b79e3b4f26aed90ca8ea1a7faa50fac). The norm bound and prime support are new; both the finite-prime cutoff conjecture and the pi-specific approximation task remain open.