# Williamson cyclic Smith exponents and the ternary fiber defect

For four symmetric circulants of odd prime-power block length, the rank of a Williamson matrix at the defining prime is controlled by **two** valuations, not an ordinary matrix Smith computation. This gives a structural explanation of the lone rank-16 case in the [order-36 census](WILLIAMSON-36-TERNARY-FIBERS.md). It does not by itself determine the permanent of that case modulo a higher power of 3.

## Two valuations

Let m=p^e with p odd and e≥1. Work over R=F_p[x]/(x^m−1)=F_p[t]/(t^m), with t=x−1. Set y=x+x^(-1)−2=t²/(1+t), and K=(m+1)/2. The subring fixed by x↦x^(-1) is exactly F_p[y]/(y^K): it has basis 1 and x^j+x^(-j) for 1≤j≤(m−1)/2, and the y powers up through y^(K−1) have distinct leading t degrees 0,2,…,m−1.

Write a,b,c,d for the degree-<K polynomial representatives in y of the four symmetric circulants. Take the valuations ν in F_p[[y]], with ν(0)=∞, and set

    α = min(ν(a),ν(b),ν(c),ν(d)),    δ = ν(a²+b²+c²+d²).
    s = min(m,2α),                    r = min(m,2(δ−α)).

For α=∞ take (s,r)=(m,m); if α is finite and δ=∞ take r=m. The rank of the Williamson array H over F_p is

    rank(H) = 2(2m−s−r).

*Proof.* The array is right multiplication by a quaternion with coefficients a,−b,−c,−d in the basis 1,i,j,ij (i²=j²=−1, ij=−ji). The quaternion algebra over F_p is M₂(F_p): for example take i=[[0,1],[-1,0]], j=[[u,v],[v,−u]] with u²+v²=−1. Such u,v exist by intersecting the set of squares with its reflected translate; both have size (p+1)/2. These four basis images are independent: 1,i span matrices commuting with i; j,ij span the complementary anticommuting space, and j is invertible. Thus the right multiplication acts by the same 2-by-2 operator on each of the two rows, and the transpose Williamson array acts by its quaternion conjugate, the 2-by-2 adjugate. In particular the determinant of the 2-by-2 symbol is a²+b²+c²+d². The minimum valuation of its entries is α because the basis change is constant and invertible. Its Smith exponents over F_p[[y]] are therefore α and δ−α, with the singular case interpreted using ∞. Substitution y=t²/(1+t) doubles all finite exponents, and reduction mod t^m caps them at m. Multiplication by t^j on R has rank m−j for 0≤j≤m. □

For a Williamson Hadamard, the norm vanishes in R and s+r≥m. In fact

    ker(H)/im(Hᵀ)  ≅  ker(Hᵀ)/im(H)  ≅  (R/(t^k))^4,
    k = s+r−m,

where R/(1) is zero; the isomorphisms are as R-modules, not a choice of signed-coordinate basis. To see this, before substitution change the 2-by-2 symbol to diagonal Smith form by invertible row and column operations. The adjugate then undergoes the dual invertible changes (up to units). After substitution and reduction this leaves multiplication by t^s and t^r in the first map and t^r and t^s in the reverse map, with t^m read as zero. In the first coordinate, ker(t^s)=(t^(m−s)) and im(t^r)=(t^r), so their quotient is one cyclic block of length r+s−m. The other coordinate does the same, as do both rows. This proof also covers s=r=m. In particular if any circulant row sum is a unit mod p, then s=0 and r=m, and ker(H)=im(Hᵀ). Hence in the maximal-rank cases one can parametrize every sign-fiber ambiguity as translation by the transpose image.

## Seven ternary block-nine rows revisited

For normalized masks with distance signs ε_j, use a(y)=1+Σ_{j=1}^4 ε_j S_j(y), where S₀=2, S₁=y+2, S_{j+1}=(y+2)S_j−S_{j−1}. Below δ is for these degree-four representatives before reduction by y^5.

| Masks | α | δ | (s,r) | rank | k |
|---|---:|---:|---|---:|---:|
| 1,2,4,8 | 1 | 5 | (2,8) | 16 | 1 |
| 1,5,6,13 | 0 | 5 | (0,9) | 18 | 0 |
| 1,6,6,14 | 0 | 7 | (0,9) | 18 | 0 |
| 2,6,7,12 | 0 | 5 | (0,9) | 18 | 0 |
| 2,12,12,13 | 0 | 6 | (0,9) | 18 | 0 |
| 5,5,7,8 | 0 | 5 | (0,9) | 18 | 0 |
| 5,8,12,14 | 0 | 5 | (0,9) | 18 | 0 |

In the exceptional case the four row sums are all −3, the y coefficients are (−28,−22,−12,2), and the norm coefficients from degree zero through eight are (36,360,1740,3132,2856,1456,420,64,4). This verifies the non-obvious α=1 and δ=5 directly. The four extra kernel directions **modulo the transpose image** in this case are all fixed under the nine-cycle, even though a representative in the original sign coordinates need not be fixed. This does not permit discarding full-orbit input states: the Hamming sign condition and the integer Glynn weight need not descend to the quotient. The next check is whether those weights can nevertheless be summed by cosets to separate the first full-orbit three-zero contribution.

This uses the distinction between individual Smith lengths and a determinant budget from the [seminar's Gram precision comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796890799124919). Here the quaternion reduction also identifies the missing cyclic layers, rather than only recovering their total size.
