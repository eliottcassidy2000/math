# Angry Bird fusion graph: a Sierpiński collapse and a six-phase 2-adic tail

Noah Snyder's introduction and the AI-written [twisted trivalent category paper, Hexagon 2612.03566v1](https://hexagonmath.org/pdf/2612.03566v1), describe a tree-of-triangles fusion graph and give its invariant-space dimension generating series. The manuscript's realization uses a weighted planar-algebra state sum and independent overlap/confluence calculations; its finite local checks are not independently audited here. The following is an unconditional theorem of the specified generating series, whether or not every categorical claim has been verified.

Let C(x)=1+x C(x)^2 be the Catalan series, and let
F(t)=1/(1-t^2 C(t+t^2))=sum a_n t^n.
The first terms are 1,0,1,1,4,11,39,140,533,... (the recurrence rather than the short list is the definition). Set S(t)=sqrt(1-4t-4t^2) with constant 1. Rationalizing the expression gives the exact identity
F(t)=[1+t(1-S(t))/2]/(1+t^3).
In particular over F2 the substitution t+t² collapses Catalan to 1/(1+t): it solves C=1+(t+t²)C² with constant 1, which uniquely specifies C. Thus F(t)=(1+t)/(1+t+t²), so a_n is odd exactly when n is not 1 mod 3. The familiar carry-free Sierpiński Pascal recursion gives this same reciprocal three-phase denominator.

## Stronger dyadic theorem

Define b_n by the six-periodic rational list (5,4,-1,-5,-4,1)/3, with n=0 the first entry. Then
```
v2(a_n - b_n) >= ceil((n+2)/2), for every n>=0.
```
In particular for every k>=1, the invariant dimensions modulo 2^k are ultimately **six-periodic**, with no cycle-length increase as the precision rises. For k>=2 the exact eventual period is six (the periodic list distinguishes shifts by 1,2,3 modulo four). A sufficient starting index is max(0,2k-3); the exact minimal preperiod can be shorter.

Proof. Write S=(1-2t) sqrt(1-8t^2/(1-2t)^2). The coefficient of the jth binomial term (j>=1) has valuation j+s_2(j), where s_2 counts binary ones: v2(binomial(1/2,j))=-j-v2(j!)=-2j+s_2(j). In expanding (1-2t)^{1-2j}, the coefficient of t^ell is an integer multiple of 2^ell. Thus for k>=2 the coefficient S_k has valuation at least ceil(k/2)+1, because j<=floor(k/2) and k-j+s_2(j)>=ceil(k/2)+1. Put B=1+t(1-S)/2. Its coefficients B_j, j>=3, consequently satisfy v2(B_j)>=ceil((j-1)/2). Hence B and S belong to the restricted 2-adic power-series ring (coefficients tend to zero), making evaluation in Z_2[t]/(1+t³) well-defined.

In that quotient direct squaring shows
S ≡ (-5+2t+4t²)/3.
Indeed the square is 1-4t-4t² using t³=-1, and the candidate agrees with 1-2t modulo four. The actual S agrees with 1-2t modulo four by its above expansion. The two square roots coincide, because their sum is 2 times a unit and the quotient is torsion-free. Hence
B ≡ (5+4t-t²)/3.
The coefficients of this last polynomial divided by 1+t³ are exactly b_n. More explicitly a_n is the finite alternating sum B_n-B_{n-3}+... while b_n uses the infinite signed sum over that residue modulo 3; the omitted tail starts at j=n+3 and has valuation at least ceil((n+2)/2). This proves the bound.

The real growth is separate: the nearest square-root singularity is t=(sqrt(2)-1)/2, whereas the mod-2^k periodic structure comes from the denominator 1+t³. Counting paths and reading their arithmetic phase are two different projections.

## Cross-session dictionary

- [Sierpiński 78557 / Rule 90 width-36 clock](sierpinski_78557_rule90_width36_clock_20261213.md) separates a binary Pascal mark from a ternary phase. Here the 3-phase is exact mod 2 and two-lift produces the 6-phase at all higher precision.
- [Nim39 Sierpiński clock](../05-knowledge/results/nim39_fraction_dynamics_20261210/SIERPINSKI-CLOCK-78557.md) uses the three-heap carry-free condition. Here it appears through the reciprocal ternary polynomial rather than an assertion that the fusion graph is the triangle.
- [Catalan central fibre period groups](erdos600_catalan_central_fibre_period_groups_20261213.md) retain the period of a named linear fibre, rather than just its count. The rational remainder in the quotient ring is the period carrier here.
- [Normalized missing-bit comparison trace](../05-knowledge/results/missing_bit_prime_knot_mixed_trace_20261209.md): the square root must be fixed by its mod-four frame, not just its square. This is a concrete analogue of keeping the extra seam bit, not a construction of absolute shtuka.

## Replay for the precise congruence

One can use the Catalan recurrence modulo 2^K, substitute t+t² by the binomial theorem, and then convolve F. This short pseudocode checks without floating point:
```python
from math import comb
M=2**18; N=120
C=[1]
for j in range(1,N+1):
    C.append(sum(C[i]*C[j-1-i] for i in range(j))%M)
c=[sum(C[j]*comb(j,n-j) for j in range((n+1)//2,n+1))%M for n in range(N+1)]
a=[1,0]
for n in range(2,N+1): a.append(sum(c[j]*a[n-2-j] for j in range(n-1))%M)
p=[5,4,-1,-5,-4,1]
for n,z in enumerate(a):
    assert (3*z-p[n%6])%(2**min(18,(n+3)//2))==0
```
The proof concerns exact coefficients for every n; the replay is optional. Neither the Sierpiński-number minimality problem nor the trivalent category coherence is independently resolved by these coefficient facts.
