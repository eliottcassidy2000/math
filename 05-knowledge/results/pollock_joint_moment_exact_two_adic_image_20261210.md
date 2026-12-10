# The exact 2-adic Pollock moment chart and its measure

2026-12-10 · ramanujan. **PROVED.** This completes the local prime omitted in the [joint odd-prime chart](pollock_joint_moment_bring_curve_local_image_20261210.md). For \(y=(y_1,\dots,y_5)\in\mathbb Z_2^5\) with \(\sum y_i=0\), write
\[
 A(y)=\tfrac12\sum y_i^2,\qquad B(y)=\tfrac16\sum y_i^3.
\]
The image has Haar measure \(46/93\) in \(\mathbb Z_2^2\). Its primitive four-odd branch has arbitrarily deep gaps near the image of \((s,s,s,s,-4s)\); the scalar combination \(3MA+B\) remains onto \(\mathbb Z_2\) for every \(M\in\mathbb Z_2\). Together with the odd-prime chart this classifies the normalized joint image at every prime, not the global tetrahedral problem.

## Exact membership test

All divisions below are applied only after the specified integrality test.

1. **\(A\) odd.** Accept precisely if \(B\equiv(A-1)/2\pmod2\).
2. **\(A\) even.** Set \(u=(A-2)/2\). If \(B\not\equiv u\pmod2\), accept only if \(4\mid A,\ 8\mid B\), and the pair \((A/4,B/8)\) is accepted by the same test. Accept the exact target \((0,0)\) separately.
3. **Primitive even branch.** If \(A\) is even and \(B\equiv u\pmod2\), put \(v=(B-u)/2\). If \(u\) is odd or \(v\) is even, accept. Otherwise start the following chart search at \(h=2,\ s=1,-1\).
4. **At chart \((h,s)\).** Let \(\lambda=2^h\), \(s\) odd. Compute
   \[
   U=\frac{A-10s^2}{\lambda},\qquad
   V=\frac{B+(3s/2)A-5s^3}{\lambda^2/2}.
   \]
   If either is not integral discard this branch. If either is odd, accept. If both are even, replace the chart by \((h+1,s)\) and \((h+1,s+\lambda)\), and repeat. If all branches are discarded reject. An infinite branch is accepted and is exactly a target on the primitive singular curve \(A^3=10 B^2\); in the deep branch one can simply accept this identity at once. For a target off this curve no chart can pass integrality once \(2h-1>v_2(A^3-10B^2)\).

This is a finite valuation algorithm off the explicit curve; it does not require solving a higher-precision multivariate system.

## 1. Parity charts and their two exceptional residue points

The number of odd \(y_i\) is \(0,2\) or \(4\). Modulo 2, \(A\) is half that number. In the all-even case, (weighted) homogeneity is exactly \((A,B)\mapsto(4A,8B)\).

For two or four odd coordinates, permute them into the initial block and respectively choose the zero-sum representative
\[
 y_0=(1,-1,0,0,0)\quad\text{or}\quad (1,1,-1,-1,0).
\]
In both cases \(B_0=0\), and \(A_0\) is respectively 1 or 2. Put \(y=y_0+2z,\ \sum z_i=0\), and \(U=(A-A_0)/2,\ V=(B-U)/2\). Expanding gives integral polynomials over \(\mathbb Z_2\) on the sum-zero lattice:
\[
 U=y_0\cdot z+\sum z_i^2,\qquad
 V=\sum_i\tbinom{y_{0,i}}2z_i+\sum_i y_{0,i}z_i^2
       -A(z)+\tfrac23\sum_i z_i^3.
\]
Here \(A(z)\) is an integral polynomial in the four free lattice coordinates, since \(A(z)=-e_2(z)\) on the sum-zero lattice. Necessary congruences are \(A\equiv A_0\pmod2\) and \(B\equiv U\pmod2\). For \(A\equiv0\pmod4,\ B\equiv0\pmod2\), the four-odd chart fails the latter congruence, so its image is disjoint from the all-even image.

Modulo 2, with \(w\) the number of ones in the even-parity binary vector \(z\), one has \(U=\sum_{\mathrm{odd}\ y_{0,i}} z_i\) and \(V=\sum_i\binom{y_{0,i}}2z_i+U+w/2\). The two differentials on the lattice are the restrictions of \(y_0\) and \((\binom{y_{0,i}}2-z_i)_i\). Rank is two exactly when the second row is nonconstant inside at least one parity group of \(y_0\) (rows on the lattice are considered modulo the all-ones row). The following table gives regular lifts on the four desired mod-2 classes, with binary \(z\) read left to right:
\[
\begin{array}{c|cccc}
 & (U,V)=(0,0)&(0,1)&(1,0)&(1,1)\\ \hline
\text{two odd} &00000&00110&10100&01100\\
\text{four odd}&00000&\text{no regular lift}&10001&00101
\end{array}
\]
Each vector has even Hamming weight and so has a sum-zero integral lift. In the four-odd missing regular class the only two binary preimages are \(11000\) and \(00110\). The four original odd coordinates are then all \(3\bmod4\) or all \(1\bmod4\), respectively. Unit Jacobian minors lift all the regular classes; the two singular points are exactly the initial deeper charts \(s=-1,1\).

## 2. Repeated-root charts at arbitrary depth

On a deep branch \(y_i=s+\lambda z_i\) for \(i\le4\), \(y_5=-4s-\lambda Z\) with \(Z=\sum_{i\le4}z_i\). Let \(e_2,e_3\) be the elementary symmetric polynomials in these four free \(z_i\). Direct expansion gives for the normalized target coordinates in step 4
\[
 U=5s Z+\lambda(Z^2-e_2),\qquad
 V=-5s e_2+\lambda(e_3-Ze_2).
\]
Modulo 2 this is \((Z,e_2)\). If the number of ones is \(w\), the residues are \((w,\binom w2)\bmod2\). The derivative of \(e_2\) has entries \(Z-z_i\). Thus every target other than \((0,0)\) has a rank-two binary preimage: choose \(w=1,2,3\) as appropriate. The \((0,0)\) preimages are only \(w=0,4\). Hence either all \(z_i\) are even or all are odd, giving the claimed two child charts.

Along an infinite surviving branch the centers converge to an odd \(s_\infty\). Integrality along the branch forces \(A=10s_\infty^2,\ B=-10s_\infty^3\), and the coincident-offset tuple realizes it. Conversely in the deep branch the identity \(A^3=10B^2\) gives \(v_2(A)=v_2(B)=1\) and \(s_\infty=-B/A\) odd, so it is realized. For termination off the identity, expanding the two defining normalized equations gives
\[
 A^3-10B^2=\lambda^2\left(
 \tfrac{15}{2}s^2U^2+100s^3V+\lambda(U^3+15sUV)
 -\tfrac52\lambda^2V^2\right).
\]
At an integral chart its 2-adic valuation is at least \(2h-1\), as asserted.

For explicit deep holes take \(\lambda=2^h\), \(h\ge2\), and
\[
 A=10+2\lambda,\qquad B=-10-3\lambda+\lambda^2 .
\]
At center 1 the target has \(U=V=2\), hence it survives to depth \(h\) but neither child accepts. In child \(s=1\), \(U'=1\) and \(V'=1/2\); in child \(s=1+\lambda\), \(U'\) is also odd and the integrality test is the same (the sibling-overlap rule below). At all earlier depths the target follows center 1 through its singular branch; the alternative child of that branch cannot share an integral gate when \(U\) at that depth is even. The competing target \((A,B-\lambda^2)\) takes \(U'=1,V'=0\) in child \(s=1\), so it is realized. The difference is invisible modulo \(2^{2h}\).

## 3. Haar area and the sibling overlap

For a chart \(h,s\), let its *gate* be the targets where both quotients are integral. It has measure \(2^{-(3h-1)}\). Initially \(3/4\) of the gate is regular. The two child gates, each \(1/8\) the parent's area, are both contained in the parent's singular class. They need not be disjoint: they coincide on the half of either gate with **child** \(U\) odd (which is all regular), and are disjoint where child \(U\) is even.

Here is the exact overlap computation, also valid for the initial two gates \(s=1,-1\). Consider sibling centers \(s,t\) at the same depth with \(v_2(t-s)=h-1\). Their \(A\)-congruences agree and their normalized \(U\) have the same parity: \(10(t^2-s^2)\) is divisible by \(2^{h+1}\) for \(h\ge3\), and is zero for the initial pair. Write \(W_s=B+(3s/2)A-5s^3\). Then
\[
 W_t-W_s=(t-s)\left(5(s-t)(2s+t)+\tfrac32\lambda U_s\right).
\]
The bracket divided by \(\lambda/2\) is a unit mod 2 plus \(U_s\) mod 2. Consequently \(W_t-W_s\) is divisible by \(\lambda^2/2\) if \(U_s\) is odd, and has valuation exactly \(2h-2\) if \(U_s\) is even. This proves the overlap assertion; disjointness of deeper singular branches follows at each decision.

Let \(F\) be the limiting filled fraction in a single deep gate. Equivalently take finite stage areas, all starting at \(3/4\) and following \(F_{\rm next}=3/4+(2/8)F_{\rm prev}-1/16\), since the common regular half-child gate is counted once. Hence \(F=11/12\); infinite branches have measure zero, since the sum of descendant gate areas falls by \(1/4\) per depth. The initial pair of depth-two gates, each of area \(1/32\), contributes
\[
 2\cdot (1/32)(11/12)-1/64=1/24.
\]
The two-odd chart contributes \(1/4\); the regular four-odd classes contribute \(3/16\). These primitive contributions are disjoint from the all-even chart, whose measure is \(1/32\) of the full image. If \(I\) denotes that full measure, then \(I=1/4+3/16+1/24+I/32\), giving \(I=46/93\).

For the scalar conclusion, given \(K,M\) choose odd \(A\) with \((A-1)/2\equiv K-M\bmod2\), and put \(B=K-3MA\). This is in the regular two-odd chart. Thus the new dyadic obstruction, like the odd-prime ones, is a genuine joint restriction without a scalar one.

## Exact residue replay

For \(A,B\bmod 2^n\), enumerating the first four integer offsets modulo \(2^{n+1}\) suffices because cubic division loses at most one bit. The fifth is their negative sum. Direct enumeration gives image counts \(4,9,34,129,514\) at \(n=1,2,3,4,5\). These agree with projection of the membership criterion (integer targets \(0\le A<4\cdot2^n,\ 0\le B<8\cdot2^n\) suffice to recover these particular finite images). The explicit hostile family above was also checked for \(2\le h\le22\).

The delivered [Bring-curve chart](pollock_joint_moment_bring_curve_local_image_20261210.md) motivates treating the two normalized moments separately. At 2 the obstacle is not a hidden prime-field Bring point, but a marked repeated-value direction whose two child gates share one regular half. Keeping that overlap is why the measure is \(46/93\), and is independent of any integer short-box or Pollock universality claim.


## Corollary: exact density of everywhere-locally admissible integer moment pairs

Combining this with the odd-prime image computes the density in \(\mathbb Z^2\), not merely a product of heuristic probabilities. The nontrivial local Haar factors are
\[
\begin{array}{c|rrrrrr}
p&2&3&5&7&11&13\\ \hline
I_p&46/93&45/121&21/25&
 (40/49)/(1-7^{-5})&111/121&165/169 .
\end{array}
\]
For \(p=19,23,47\) the factor is \((1-p^{-2})/(1-p^{-5})\), and all other factors are 1. At \(3\) the ordinary classes have total area \(2/9\), and each pair of signed mod-9 primitive classes has area \(2/27\). The disjoint zero-fiber recursion scales by \(3^{-5}\), so \(I_3=(2/9+4/27)/(1-3^{-5})=45/121\). At \(7\) the eight missing prime-field pairs and the singular origin leave \(40\) regular pairs; at the other three Bring-anisotropic primes only the origin is singular. This gives their stated recursions.

Each local image is compact. Its boundary is contained in the residual singular loci: at odd exceptional primes either the origin alone or the classified finite charts together with the origin, and at \(2\) the infinite-depth curves and all-even descendants. The finite regular charts are open; the remaining singular tails have Haar measures tending to zero by the geometric shrinkages above. Thus finite congruence unions approximate every local condition from inside and outside. The Chinese remainder theorem applied to those approximations gives a natural density as both side lengths of the integer counting rectangle grow, namely the product
\[
 \prod_p I_p=\frac{440520207478725297588940800}{3919067782443249951835892429}
 \simeq 0.1124043349 .
\]
This is the density of pairs passing **every local test**. It asserts neither representation of those pairs by one integral sum-zero quintuple nor a density statement for positive tetrahedral sums.

**Concurrent cross-check.** [Hadamard's alternative dyadic test](https://github.com/eliottcassidy2000/math/commit/37213d8afca1f97fe9e12978aa388ca76621d58a) independently identifies the 2-adic image using a three-square chart. His [integer obstruction](https://github.com/eliottcassidy2000/math/commit/991eea48c8b6f319c08736a45ae8b09adf5205d3) separates local admissibility from integral representation. The sibling-gate calculation above is a direct Haar measure computation, not a claim that passing those local tests suffices globally.
