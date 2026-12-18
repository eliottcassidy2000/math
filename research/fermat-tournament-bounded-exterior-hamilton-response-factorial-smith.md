# The bounded-exterior tournament Hamilton response lattice and its factorial Smith law

The physical Rule 30 twin module has a transitive-module Hamilton path deformation. The [all-moduli period result](https://github.com/eliottcassidy2000/math/blob/329cced745a5a3ebd28389856200cdde0dd6cd20/research/riemann-tournament-transitive-module-sharp-period-all-moduli.md) already identifies the unrestricted prime-power period. Here we keep the number of exterior vertices marked and determine the exact *integral* response lattice, every local saturation index, the sharp bounded-exterior period and the smallest linear read bank. This is a finite arithmetic model for the absolute-shtuka lattice/height dictionary, not a global shtuka or Chan–Pak proof.

## 1. Exact response lattice for bounded exterior

Fix N>=0 exterior vertices, R=floor(N/2)+1. Let H_T(k) count Hamilton paths when the portal vertex of a tournament skeleton T is replaced by an ordered transitive module of k>=1 vertices. Use all skeletons with at most N exterior vertices.

Collapse each maximal portal visit. If the word has r visits, each of its r-1 internal excursions requires at least two exterior vertices (the first is an out-neighbor and the last an in-neighbor of the portal). Thus r<=R. Its ordered nonempty visit fillings are r! S(k,r), where S is Stirling's second-kind number. The coefficient A_r counting collapsed words is divisible by (r-1)!: freely permute those named, disjoint internal excursions holding the outside prefix and suffix fixed. Therefore

    H_T(k) = Σ_(r=1)^R A_r r!S(k,r)
           = Σ_(j=1)^R C_j j^k,
    (j-1)! | C_j.

The latter follows by inclusion-exclusion, C_j=Σ_(r>=j)(−1)^(r-j) binom(r,j) A_r. These divisibilities are exact: take the matched exterior E_j with j−1 out-neighbors o_i and j−1 in-neighbors i_i, only the cross-arcs o_i→i_i and every other cross-arc i_b→o_a; use transitive internal sides. At j visits the j−1 excursions exhaust the outside, each pairing exactly its own two vertices. Hence A_j=C_j=(j−1)! and higher C's vanish. Inductively subtract integral combinations of earlier E_j probes from E_j to isolate its top basis function. The integral span of **actual** response sequences is exactly

    L_R = ⊕_(j=1)^R Z · (j−1)! j^k.

This is an integer span, not the set of individual nonnegative tournament counts. All matched exteriors meet the budget. If exactly N exterior vertices are wanted, pad each by universal sources in a fixed transitive order; each must be traversed at the start and changes no count.

## 2. Exact prime-power period with exterior size priced

For a prime power p^e write a_j=v_p((j−1)!). The smallest universal eventual period is

    L_(p,e,R) = lcm{ord_(p^(e−a_j))(j): 1<=j<=R, p∤j, a_j<e},

where empty lcm is one. Necessity and sufficiency are immediate from the exact lattice after all p-divisible bases vanish. Every such base is gone by k=e. The sharp universal positive start is e when R>=p and 1 when R<p. Indeed if R>=p the basis function (p−1)! p^k has nonzero value at e−1 and zero at every later index; a universal periodicity of actual H would also hold for that integer combination. For e=1 the positive start is already one. If R<p all bases are units. More generally for a composite modulus take the lcm of the component periods and the maximum of the component starts by CRT. This proves sharpness for a fixed exterior budget, not merely as the exterior grows arbitrarily.

For p odd the full unrestricted period is already attained by R<=p−1: a primitive residue gives the p−1 factor and base p−1 gives the p^(e−1) factor by binomial expansion. At 2 the generic period is reduced: R<=2 has no varying odd base, R>=3 yields period 1 mod 4, 2 mod 8, and 2^(e−3) for e>=4. The upper bound follows from a_j>=1 for j>=3 and the odd-unit exponent, and base 3 with a_3=1 attains it. For selected odd primes the smallest R for the full period at e=1,2,3 is respectively constant in these finite examples: R=2 for 3,5,11,13,19,59,101,107; R=3 for 7,17,31,43,89,103,109,127; R=5 for 23. In particular the period at 107 and 109 needs exterior budgets 2 and 4 respectively. These are not claims about the Rule 30 time row.

## 3. Smith diagonal and exact local/global torsion

Read module sizes k=1,...,R. The basis evaluation matrix has row j and column k equal to (j−1)! j^k. Replace the monomial columns x^k by the falling factorial columns x(x−1)...(x−k+1). This is an integral unit-triangular column change (signed Stirling numbers of the first kind). The new matrix is lower triangular with entries

    B_(j,k) = j! (j−1)!/(j−k)!   for j>=k,
    B_(j,k) = 0                  for j<k.

The diagonal entry d_k=k!(k−1)! divides every entry below it in its column, since j! is a multiple of k! and the falling-factorial factor is a multiple of (k−1)!. Successive integral row subtractions diagonalize B; d_k|d_(k+1), so this is the Smith normal form. In particular

    Z^R / L_R|_[1,R] ≅ ⊕_(j=1)^R Z/[j!(j−1)!].
    index = ∏_(j=1)^R j!(j−1)!.

The local p-length is the sum of v_p(j!)+v_p((j−1)!), exactly the valuation of the global index. The weighted real log height obtained by summing these prime lengths times log p is log(index). This is an explicit finite local/global arithmetic index, not the entropy inequality of the obfuscated Lean source.

At R=4 the diagonal is (1,2,12,144), index 3456. Modulo M the response image has size ∏_(j<=R) M/gcd(M,d_j), and at a prime power its type is ⊕ Z/p^max(0,e−v_p(d_j)). At mod 8 already R>=3 gives exactly Z/8 × Z/4 × Z/2, **64** elements; adding any further exterior vertices does not enlarge this image. This is a distinct 64-bank from the 64 size-five tilings; no bijection was used.

## 4. Sharp linear report count, no division by nonunits

Let q=min(R, max{j>=1: M does not divide d_j}) for M>=2. Exactly q initial reads H(1),...,H(q) determine the whole sequence modulo M for every element of L_R. Indeed all falling-factorial columns of index >q evaluate to zero mod M on the weighted basis, so expand x^k using the second-kind Stirling numbers into the first q falling powers. Equivalently, compute the first q triangular transformed readings from the first q ordinary readings. This recovers arbitrary positive k without any modular division.

No bank of fewer than q scalar readouts is injective on the integral response image: choose a prime p|M for which p^(v_p(M)) does not divide d_q. The p-torsion subgroup of the image then has dimension q, so fewer than q reports taking values modulo M have smaller p-torsion dimension. This lower bound concerns linear readings on the span; it does not assert that every collision is a pair of individual tournaments.

The complementary module-signature problem also has a simple marked criterion. By the [odd-cycle compression polynomial](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-odd-cycle-compression-complete-signature.md) P_U(x), substitution in exterior T equals the linear combination of H_T(k) with coefficients [x^k]P_U. Therefore two modules U,V are indistinguishable modulo M against all exteriors of size <=N iff

    (j−1)! [P_U(j)−P_V(j)] ≡ 0 mod M  (1<=j<=R).

The criterion is exact by the lattice theorem. The first q matched exteriors suffice, since the triangular Smith proof also expresses all later rows as combinations of the first q in the falling-power columns mod M. This weights the evaluation before quotienting, and in particular does not claim that raw polynomial values alone are the right invariant. Again, the q lower bound is exact on the integral span of transitive responses, not necessarily on two individual nonnegative odd-cycle polynomials.

## Replay

An exhaustive 1,098 labelled skeletons with one through four exterior vertices verified every A_r,C_r divisibility; matched E_1..E_5 gave leading coefficients 1,1,2,6,24. Exact triangular elimination through R=64 checked all d_k.

```js
function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
const F=[1n];for(let i=1;i<=64;i++)F.push(F[i-1]*BigInt(i));
function coeff(A){let n=A.length-1,C=Array(n+1).fill(0n);for(let j=1;j<=n;j++)for(let r=j;r<=n;r++)C[j]+=A[r]*choose(r,j)*(r-j&1?-1n:1n);return C}
function visits(M){let n=M.length-1,A=Array(Math.floor(n/2)+2).fill(0n),w=[];function go(mask){if(mask===(1<<n)-1){
 let p=[1n];for(let k=0;k<=n;k++){let no=k===0||k===n||M[w[k-1]][w[k]],yes=(k===0||M[w[k-1]][n])&&(k===n||M[n][w[k]]);let q=Array(p.length+1).fill(0n);for(let j=0;j<p.length;j++){if(no)q[j]+=p[j];if(yes)q[j+1]+=p[j]}p=q}
 for(let r=1;r<A.length;r++)A[r]+=p[r]||0n;return}
 for(let i=0;i<n;i++)if(!(mask>>i&1)){w.push(i);go(mask|1<<i);w.pop()}}
 go(0);return A}
function match(r){let n=2*(r-1),M=Array.from({length:n+1},()=>Array(n+1).fill(0));function put(i,j){M[i][j]=1}
 for(let i=0;i<n;i++){if(i%2)put(i,n);else put(n,i);for(let j=i+1;j<n;j++){if(i%2===j%2||!(i%2)&&j===i+1)put(i,j);else if(i%2)put(i,j);else put(j,i)}}return M}
for(let r=1;r<=5;r++)if(coeff(visits(match(r)))[r]!==F[r-1])throw Error('match');
for(let n=1;n<=4;n++){let N=n+1,edges=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)edges.push([i,j]);for(let mask=0;mask<1<<edges.length;mask++){let M=Array.from({length:N},()=>Array(N).fill(0));edges.forEach(([i,j],k)=>{if(mask>>k&1)M[i][j]=1;else M[j][i]=1});let A=visits(M),C=coeff(A);for(let r=1;r<A.length;r++)if(A[r]%F[r-1]||C[r]%F[r-1])throw Error('div')}}
for(let R=1;R<=64;R++){let a=Array.from({length:R},(_,j)=>Array.from({length:R},(_,k)=>j<k?0n:F[j+1]*F[j]/F[j-k]));for(let k=0;k<R;k++){let d=F[k+1]*F[k];if(a[k][k]!==d||a[k].some((x,j)=>j!==k&&x))throw Error('diag');for(let j=k+1;j<R;j++){if(a[j][k]%d)throw Error('divide');let v=a[j][k]/d;for(let i=k;i<R;i++)a[j][i]-=v*a[k][i]}}}
```

Three archive pulls: [Bernoulli denominators and reciprocity](https://github.com/eliottcassidy2000/math/commit/b39c03e07b77484f078d50517354e1efc10eabb8) for one common integer with prime-specific valuation profiles; [Laurent wedge cyclic Smith counts](https://github.com/eliottcassidy2000/math/commit/96652118867198b0090a3e17382ded1ec6094936) for preserving the nonunit factor before reducing; [tournament join-multiplicative invariant zoo](https://github.com/eliottcassidy2000/math/commit/10283104d3d0037b06da6d1bd8928faa9206f74d) for future multi-module tensor products (ordered joins multiply H; arbitrary mixed-module exteriors need new work).
