# Full generalized weight hierarchy for two separated Hasse blocks

Continue the [two-direction proof](https://github.com/eliottcassidy2000/math/blob/e3837469c18999524c0e4d2de2e7ba98e9619a1b/research/witt-two-periodic-hasse-blocks-second-hamming-weight.md), and its [third/fourth extension](https://github.com/eliottcassidy2000/math/blob/1e379705b8db9573d4e7bb78c23190e7a47b693f/research/witt-two-periodic-hasse-blocks-third-fourth-hamming-weights.md). Let K=F_(Q²), Q=p^d, s=p^r<Q. Evaluate all bidegree ≤(s−1,s−1) polynomials on (x,x^Q), x∈K. For an h-dimensional subspace with 1≤h≤s², put
```
v₀ = ceil(sqrt(h)) − 1,    u₀ = s−1−v₀,
j = (v₀+1)² − h.
```
If Q≥2(s−1)², or more generally Q+1>max_(v₀<w≤s−1) 2w²/(w−v₀) (empty max zero), then the h-th generalized Hamming weight is
```
d_h = Q² − u₀(Q+1) − j.
```
Every extremizer has symmetric common divisor, up to scalar, of bidegree (u₀,u₀) and with exactly u₀(Q+1) distinct affine zeros on the Frobenius graph. After taking it out the subspace is precisely the degree-(v₀,v₀) space vanishing at j other named sites. For Q=9,s=3 the complete sequence is 61,69,70,71,77,78,79,80,81. This is a local support theorem, not an integral or cross-prime construction.

Proof. Take a polynomial subspace U of dimension h with gcd G of bidegree (a,b). Let * be coefficient Q-power and interchange of variables; on the named graph it acts by Q-power on values. Let D=gcd(G,G*) have equal bidegree (u,u), and put w=s−1−u. Since U/D lies in a space of dimension (w+1)², w≥v₀.

If w>v₀, use the common-zero bound from the two-direction proof. It extends verbatim to any h≥2: in U/G take two generic linear combinations over the algebraic closure with no common component (for each irreducible factor in one nonzero element, a second may avoid its proper coefficient subspace, because gcd(U/G)=1). The common zeros on the named finite graph remain zeros of these combinations. If h=1 the residual space consists of a nonzero constant and the residual contribution is zero. Thus the original common zeros have count at most
```
u(Q+1)+(a−u)²+(b−u)²+2(s−1−a)(s−1−b)
≤ u(Q+1)+2w² < u₀(Q+1).
```
The first inequality uses the degree bound on D and Bézout applied to the coprime G/D and (G/D)*, then to the gcd-free residual. The last inequality is the assumed separation. Q≥2(s−1)² ensures it for all h.

If w=v₀, the residual subspace has codimension j in bidegree (v₀,v₀). Any ≤2v₀+1 distinct named sites impose independent evaluations on that whole space: to isolate one, allocate the other sites across factors X−x and Y−x^Q, with capacity v₀ per coordinate, and multiply. Since j≤2v₀, the residual common zero count is at most j. The degree bound gives at most u₀(Q+1) common zeros from D. Equality forces both bounds sharp and the two zero sets disjoint. The subspace with the j prescribed zeros has dimension h, so it is the entire residual space required by the classification.

For attainment, pick u₀ distinct nonzero norm fibers, each with Q+1 sites, and multiply their defining factors. Pick any j other sites and use the entire residual space vanishing on them. There are enough outside sites since u₀≤s−1<Q−1 and j≤2v₀; the degree-and-rank bound then gives equality. If r=d the ambient code is instead the space of all functions and d_h=h.
