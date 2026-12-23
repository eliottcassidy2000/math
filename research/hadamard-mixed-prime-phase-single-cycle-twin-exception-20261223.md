# Pass180 — longer mixed phase lengths and a twin-prime exception
Roots: catalan-cross-ratio-twin-sandwich, artin-finite-cutoff-and-quadratic-tail, adjacent-companion-traces-recover-directional-shift-stabilizers. Independent pure math.

For two distinct odd primes p<q and length L=n-2<pq, the multiplicity-board decomposition of pass179 gives unique nonnegative integers A,B with pA+qB=L (or no such integers, ruling out the conference). If either vanishes, projection onto the other prime phase gives a prime-alphabet conference, already excluded.

Suppose B=1, A>=1 (A odd since L even). Each row pair contains exactly one q-cycle and A p-cycles. The p-phase projection obeys the identical equation W²=(L+1)I+qX and X_ij=(R_i/R_j W_ij^-2)^(1/q mod p), because all p-cycles have unit product and zero sum in the p coordinate. Normalize f to t→t²-c, c=(L+1)/q²<1 (L<pq). Every real periodic orbit is fixed or has period 2: it stays >=-c; [-c,0) is invariant and g is decreasing there, so g² increasing, whereas on [0,infinity) g increasing. A real period-2 pair requires 4(L+1)>3q², by the nonfixed equation x²+qx+q²-(L+1)=0.

If q ≠ -2 mod p, equalize R_i and get σ(W)=f(W) with σ exponent -2/q. Then σ²(W)=W, so that exponent must be ±1 or every entry is 1 (impossible). +1 would be q=-2 excluded here. Hence q≡2 modp. Further if q>=3p+2, c<1/2, no period2. Since q is odd, q≡2 modp with q>p otherwise forces q=p+2: a literal twin-prime exception. If 4(L+1)<=3q², no nonfixed pair and again no solution.

For q=-2 modp, X=DWD*, D^p=I, so f^p(W)=W; odd p excludes the period2 possibility even when it exists. The fixed-eigenvalue equation x²-qx-(L+1)=0 cannot have irrational roots because trace zero forces equal multiplicities and positive trace. If rational, write roots q+b,-b, b positive integer. Then L+1=b(q+b), and Ap=(b-1)(q+b+1). Reduction modulo p gives (b-1)^2=0, hence b=1 or b>=p+1. The former contradicts A>=1; latter contradicts L<pq. Thus this gauge case is always excluded.

Conclusion: below length pq, with a single q-cycle in each pair, the only surviving parameter family has literal twin primes q=p+2 and length L>3q²/4-1. No existence within that family has been claimed. This is the user's sandwich motif with an exact quantitative threshold, not a numerical echo.
