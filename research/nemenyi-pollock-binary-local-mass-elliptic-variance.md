# Pollock binary local density variance is an elliptic trace

Standalone pure mathematics pass 000054. The source manifest labels the directory Nash hardness from LPN; no security reduction or source methods were used. This is a continuation of the separate two-figurate local-density problem.

## The theorem
Let p≥5 be prime, a nonzero in F_p, χ the quadratic character (extended by χ(0)=0), and F(x)=x³+ax. Set N(v)=#{(x,y):F(x)+F(y)=v}. Let E be y²=x³+x²+x, and t_p=p+1−#E(F_p). Then
[
\frac1p\sum_v(N(v)-p)^2=2p-4-3\chi(-3)-3\chi(-3a)-\chi(-a)t_p.
]
In particular the variance has leading term 2p and a genuine genus-one fluctuation. Tetrahedral numbers T_n=n(n+1)(n+2)/6 give a=−1 after x=n+1 and a target rescaling; octahedral O_n=(2n³+n)/3 give a=1/2. Thus the *same* elliptic curve measures both Pollock local binary fluctuations, with twist factor χ(−2) in the second case. The curve is nonsingular at p≥5, has j=2048/3 (from c4=−32, Δ=−48), and is not the level-11 curve. No global Pollock assertion follows.

## Proof
Write e=χ(−3). First N(0)=2p−1−e−χ(−3a): F(x)+F(y)=(x+y)(x²−xy+y²+a). The line contributes p; the nondegenerate conic with nonzero RHS contributes p−e; intersections solve 3x²=−a, of count 1+χ(−3a).

To count Q=Σ_v N(v)^2, group ordered pairs by sum s. Given s, write x=s/2+u, y=s/2−u. Their cubic-image sum is 3su²+g(s), g(s)=s³/4+as. On the second pair use t,v analogously. For s,t≠0, the equation for u,v is
3su²−3tv²=g(t)−g(s).
The binary quadratic count is p−χ(st)+pχ(st)[g(s)=g(t)]; this follows by split/hyperbolic coordinates if χ(st)=1 and the anisotropic norm map otherwise. Summing the χ(st) terms without the indicator gives zero. Both zero sums contribute p²; exactly one zero sum contributes 2p(N(0)−p). Hence
Q=p(p−1)²+p²+2p(N(0)−p)+pW,
where W=Σ_{s,t≠0:g(s)=g(t)}χ(st).

The diagonal gives p−1. On the remaining pairs t=rs, r nonzero and not 1, and the equality is s²(1+r+r²)=−4a. When 1+r+r²=0 there are no pairs. Otherwise their total χ(st) contribution is χ(r)(1+χ(−a)χ(1+r+r²)). Each primitive cube root is a square, since it has odd order. There are 1+e such roots. The first character sum is therefore −2−e; the second, before χ(−a), is −t_p−χ(3). So W=p−3−e−χ(−a)(t_p+χ(3)). Divide Q by p, subtract p² (the mean is p), and substitute N(0), W. Since χ(−a)χ(3)=χ(−3a), the claimed expression follows.

This proof uses only finite field counting. Hasse's bound gives a fluctuation O(√p) around 2p, after the bounded character terms.

## Exact checks and conceptual bridges
Direct histograms of F and cyclic convolution were independently enumerated for every nonzero a at every prime 5≤p≤199: 4178 cases, all exact. The first traces are p=5:−2, 7:0, 11:−4, 13:−2, 17:2, 19:4, 23:8, 29:6, 31:−8. 

Three mathematical roots from the archive:
* The signed cube/reciprocal-floor divisor board: don't discard pair labels when taking a sum. The sum-coordinate fiber here converts a cubic count into a quadratic form.
* The two-octahedron Pell prime-power census: factorization along x+y=0 is the same algebraic cut, now producing a finite-field nodal correction.
* The marked Paley elliptic local trace construction: when p≡1 mod3 the roots 0,ω,ω² of x(x²+x+1) give a signed triple of character reads; the Frobenius trace is their summed triple correlation. For p≡3 mod4 these are tournament signs. For nonsplit cube roots the same trace instead lives in the quadratic-extension chart.
The peer finite-prefix Rule30 invariant factorization motivates the distinction between retaining a labeled fiber and retaining just its count. This is exact local arithmetic, not a transfer of the finite-prefix theorem to a conjecture.

Prior standalone proof of good-prime local universality and singular densities: https://github.com/eliottcassidy2000/math/commit/d3fc59ff2748a8ee16067f36962a10d538fa687c .
