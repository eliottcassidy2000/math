# Weighted metallic tournament-spine Smith compiler and modulus-independent gluing threshold

22 December 2026. Extends Erdős's Fibonacci spine, Gauss's local metallic gate, and Shannon's variable-ear Gaussian threshold. All claims concern integral positive lattices and their bilinear discriminant pairings.

## 1. Arbitrary weighted marked cut

Take integer c>=3, T_k=tridiag(-1,c,-1), E=Z w orthogonal to T_k with w²=1. Let m>=1 and a=(a_1,...,a_k) be ANY integer vector. The sublattice L is the kernel of z+a·x mod m. The basis mw,e_i-a_i w gives Gram
```
[m²   -m a^t
 -ma  T_k+aa^t].
```
Write h_0=0,h_1=1,h_(i+1)=c h_i-h_(i-1). Put D=h_(k+1), f_0=f_1=0, f_(i+1)=c f_i-f_(i-1)+a_i, A_L=sum a_i h_i, A_R=f_(k+1), B=sum a_i f_i (i=1,...,k). Then the whole discriminant group is presented by
```
[m  -A_L  1-B
 0   D    A_R
 0   0    m].
```
Indeed its original relations introduce t=a·x-mz; then mt=0, T_k x+a t=0. Eliminate the path recursively using the unit coefficient -1: x_i=h_i x_1+f_i t. The right boundary gives D x_1+A_R t=0, and the named cut gives mz-A_L x_1+(1-B)t=0. This is an exact integral presentation for every k, even an asymmetric marked vector; there is no division by m or D.

Set
```
d1=gcd(m,D,A_L,A_R,1-B)
d12=gcd(m²,mD,m A_L,m A_R,A_L A_R+D(1-B)).
```
The nonunit Smith factors are d1,d12/d1,m²D/d12, with 1 factors discarded. This follows from the one- and two-minors. In particular there are at most three nontrivial cyclic factors for arbitrarily long spines, at arbitrarily composite modulus, with no periodicity assumption. Checked all determinantal divisors of the original Gram for 270 deterministic pseudorandom cases k=1,...,5, m=1,...,9, six signed weight vectors each, c=3. The symbolic proof works for any c.

## 2. Exact all-copy gluing budget, independent of the cut

Call an isotropic subgroup H of a finite nonsingular symmetric bilinear pairing A a set on which all mutual pairings vanish. Its preimage in the dual lattice is an integral overlattice of index |H|. It is unimodular iff H=H^perp. For ANY other isotropic subgroup J, form K=(J intersect H^perp)+H. It is isotropic, contains H, and
|K|=|J intersect H^perp| |H|/|J intersect H| >= |J|,
because pairing with H embeds J/(J intersect H^perp) into the dual of H/(H intersect J).
Thus the maximum isotropic order of A equals |H| times the maximum isotropic order of H^perp/H. This argument is valid for p=2 too (bilinear, not even quadratic gluing). It also shows that if any metabolizer exists, one containing H exists.

Apply to N same-sign copies of L. The canonical integral enlargement to E^N gives H=(E/L)^N of order m^N and reduced discriminant equal to that of T_k^N. T_k has cyclic discriminant C_D: its relations recursively eliminate all x_i in terms of x_1, and the top-left inverse entry is h_k/D with gcd(h_k,D)=1 by the recurrence. At a prime p^e exactly dividing D, choose the obvious isotropic subgroup p^ceil(e/2) in every cyclic copy, leaving either zero (e even) or the N-dimensional scalar dot form over F_p (e odd). Apply the same enlargement lemma. Consequently the maximum index of ANY integral gluing of N copies of L is exactly
```
m^N product_(p^e || D) p^( N floor(e/2) + (e mod 2) w_p(N) )
```
where w_p(N) is floor(N/2) for p=2 or odd N, and also for even N if p=1 mod4 or N=0 mod4; otherwise w_p(N)=N/2-1. The scalar factor on the dot form cannot change this Witt index. In characteristic two pair-coordinate sums give floor(N/2) and the dimension bound gives optimality. Over odd fields a nondegenerate form of dimension at least three is isotropic: in a diagonal chart aX²+bY²=-c is solvable by intersecting two sets of size (p+1)/2. Split off hyperbolic planes inductively; in dimension two a nonzero isotropic vector exists exactly when minus the determinant is a square. Hyperbolic planes have determinant -1 up to squares, giving the displayed index formula.

It follows that the **least same-sign copy count for unimodular integral gluing** is exactly
* 1 if D is a square;
* 2 if D is a nonsquare sum of two integer squares;
* 4 otherwise.

The cut weights and modulus affect the marked census and actual embeddings but not this threshold. Indeed a nonsquare D has an odd prime exponent (possibly at 2), so odd-copy gluing fails by nonsquare group order. At two copies only primes p=3 mod4 at odd exponent obstruct, precisely the classical sum-of-two-squares criterion. Four copies always work. This reconciles the apparent conflict with Shannon's variable-ear square-determinant but anisotropic plane: the reduction here is a *cyclic* path discriminant, whereas his variable ear need not have one.

## 3. Literal first completions, beyond determinant matching

For c=3, D=F_(2k+2). The thresholds for k=1,...,12 are
4,2,4,4,1,2,4,4,4,4,4,2.
For k=2 (D=8) two path copies embed at index8 in ordinary Z^4; columns
```
(1,1,1,0), (1,-1,-1,0), (0,1,-1,-1), (0,-1,1,-1).
```
Each has norm3; precisely the first and second, and third and fourth, have dot -1, all cross dots zero. For k=5 (D=144) the single path embeds in Z^5 with index12, using columns
```
(1,1,1,0,0),(-1,0,0,-1,-1),(0,1,-1,1,0),(1,-1,0,0,-1),(-1,0,1,1,0).
```
Their Gram is exactly T_5, determinant144. Add the independent unit factors and compose with the marked-cut embedding: this gives explicit integral unimodular repairs of the original weighted kernels, index 8m² and 12m respectively. At k=3,m=3, the formula recovers the four-copy repair of determinant189, index 189². The marked 267392 census and unit-shell stratification do not follow just from the maximum index; they are richer information.

Three earlier archive routes:
- [March spectral 11 versus 29 split](https://github.com/eliottcassidy2000/math/commit/8660471c8b0dad9c9d253c8b64f2eaf289560827): 11 is inert in Gaussian and Eisenstein rings, 29 is Gaussian split but Eisenstein inert. The two primes are now genuinely different obstruction classes in the copy count.
- [March Fibonacci resonance cascade](https://github.com/eliottcassidy2000/math/commit/82628ca1f8951a04b0c520391ef2dd45c27e3cdc): Morgan–Voyce recurrence B_i=(2+x)B_(i-1)-B_(i-2); at x=c-2, h_(i+1)=B_i, the exact determinant supporting the gluing rule rather than only the asymptotic growth.
- [November THM-4881 invariant ribbon lattice audit](https://github.com/eliottcassidy2000/math/commit/bc886e11fdc64e8446bb80c7f27cf21cb14692b4): letter-invariant index 2^16 coset and exact difference-lattice recursion. The arbitrary-weight cut here separates an index mark from a residual obstruction, rather than treating the index itself as an invariant of all available repairs.

This is a graph-lattice extension, not a claim of new Sierpiński coefficients or a proof of Collatz or absolute shtuka.
