# Ordinary BSD jet kernels: exact Smith loss from Ferrers diagrams

This extends [Hardy's three-divisor replay](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), the [finite-power binomial carry test](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md), and the [Ferrers erasure hierarchy](https://github.com/eliottcassidy2000/math/blob/359b8057dd494e7a7fea5abd53dceca83171b9de/research/heraclitus-bsd-rainbow-box-ferrers-worst-erasure-hierarchy.md). For parallel special cases see [Weil's three-jet Smith calculation](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md), [Hadamard's carry-free staircase](https://github.com/eliottcassidy2000/math/blob/a3efd343ff4a1896c246fb8ed1be62a57249fd83/research/hadamard-bsd-ordinary-shortening-carry-free-smith-spectrum.md), and [Parmenides's ramification splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md); the present formula applies to each shorter packet in that splitting. Here a Ferrers diagram indexes a minor that certifies *intrinsic image length*, not a vanishing shape chosen in advance.

**Scope.** This is the ordinary one-coordinate binomial model of a common jet kernel at a good prime, not the mixed-family comparison or saturated endpoint in the [BSD manuscript, §15.5–15.6](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61322-L61418). In Hardy's model the two order-one diagonals identify the three pencil coordinates and the order-r bracket leaves the dual of the r-jet algebra. Taking more than r jets before imposing the bracket does not alter the image of the multiplier on this dual.

## Full Smith profile, not only the first nonzero digit

Over Z_p let M multiply by (p^a+g)^K on Z_p[g]/(g^r), with a,K,r positive integers. Transposing M gives the dual map and does not change its Smith exponents. If A_s is the sum of the smallest s Smith exponents, set A_0=0. Then, with v_p(0)=∞,

    A_s = min over λ contained in (s^(r−s)) of
          a(sK−|λ|) + v_p(s_λ(1^K)).

Only nonzero specializations enter the minimum. The notation (s^(r−s)) means a rectangle of width s and height r−s; s_λ(1^K) is the Schur polynomial at K copies of 1. The loss at precision D is Σ_s max(0,D−(A_s−A_(s−1))).

**Proof.** Number rows and columns starting at zero. An entry at row i and column j is p^(a(K−i+j)) binom(K,i−j) if 0≤i−j≤K, and zero otherwise. Every nonzero term in a minor has the same p-power a(sK−Σi+Σj). For increasing indices (i_1,…,i_s) and (j_1,…,j_s), define λ'_u=i_(s+1−u)−s+u and μ'_u=j_(s+1−u)−s+u. These are partitions in the conjugate rectangle. If some i_k<j_k, the minor is zero: the first k chosen rows can use at most k−1 chosen columns. Otherwise μ⊆λ. Reverse rows and columns; dual Jacobi–Trudi identifies the remaining integer determinant with s_(λ/μ)(1^K).

Expand this skew Schur polynomial by Littlewood–Richardson. Each contributing straight shape ν lies in λ and has |ν|=|λ|−|μ|. Indeed c^λ_(μν)=c^λ_(νμ), and the latter coefficient vanishes unless ν⊆λ. Thus the p-weighted skew determinant is an integral linear combination of straight determinants of the *same* weight. Every one of those is a minor with the first s columns (take μ empty), so these columns generate the complete ideal of s-minors. The valuation of that ideal is A_s. This proof includes K<r; negative weights can be ignored because a nonzero minor has at least one nonzero determinant term, hence its total exponent is nonnegative.

For arithmetic evaluation use the [hook-content formula](https://www2.math.upenn.edu/~panova/skew_hook_paper.pdf): s_λ(1^K)=∏_(i,j in λ)(K+j−i)/h_(i,j) when λ has at most K rows, and is zero otherwise. In the generic unit case the largest diagram wins. For instance p>K+r−1 suffices; if K≥r−1 this gives Smith exponents a(K−r+2s−1), s=1,…,r. The corner determinant at λ=(s^(r−s)), for K≥r−s, is also the classical [MacMahon boxed plane-partition count](https://www.mat.univie.ac.at/~slc/s/s42kratt.pdf) with dimensions s, r−s, K−r+s. The rectangular count alone is not always the winner.

## Prime-power exponent: a one-variable formula

If K=p^m, m≥1, and r≤p, then

    A_s = a s K + min_(0≤d≤min(s,r−s)) (m d − a d(r−d)).

In the hook-content formula every hook length is ≤r−1 and every off-diagonal content is nonzero of absolute value <p. Only the d diagonal cells contribute p-valuation, exactly m each. Among Ferrers diagrams with Durfee square d in the rectangle, the biggest fills the top d rows and left d columns and has area d(r−d). This proves the minimum formula. In particular when m≥a(r−1) every Smith exponent is aK; for smaller m a nonrectangular diagram can win.

At p=5,a=1,K=125,r=5, the full profile is (124,125,125,125,126). For the 2-minor, the 2-by-3 corner pays valuation 250; the shape (2,1,1) of area four pays 249. At determinant precision 250 the Ferrers minor is nonzero and the corner is zero. This distinction is at the level of the 2-minor, not the precision of the original jet map. In Hardy's original r=3,p=5 models the profiles for K=4 and K=5 are respectively (2,5,5) and (4,5,6). Thus the one-digit distinction at precision 3 is followed by a second distinction at precision 4: two digits versus zero.

## Replay

The following exact check compares the full bank of minors with the Ferrers bank, then checks the prime-power reduction separately. A binomial determinant strips off the common p-power before computing a valuation. The division in bin is exact.
```js
function comb(n,k,b=0){if(!k)return [[]];let z=[];for(let i=b;i<=n-k;i++)for(const v of comb(n,k-1,i+1))z.push([i,...v]);return z}
function bin(n,k){if(k<0||k>n)return 0n;let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(n-i+1)/BigInt(i);return t}
function det(M){const n=M.length;if(!n)return 1n;let s=0n;for(let i=0;i<n;i++)if(M[0][i])s+=(i%2?-1n:1n)*M[0][i]*det(M.slice(1).map(r=>r.filter((_,j)=>i!==j)));return s}
function v(x,p){if(x===0n)return Infinity;let r=0;while(x%BigInt(p)===0n){r++;x/=BigInt(p)}return r}
function run(p,a,K,r){let all=[0],straight=[0],corners=[0];for(let s=1;s<=r;s++){const c=comb(r,s), vals=(I,J)=>a*(s*K-I.reduce((a,b)=>a+b,0)+J.reduce((a,b)=>a+b,0))+v(det(I.map(i=>J.map(j=>bin(K,i-j)))),p), J0=c[0];all.push(Math.min(...c.flatMap(I=>c.map(J=>vals(I,J)))));straight.push(Math.min(...c.map(I=>vals(I,J0))));corners.push(vals(c.at(-1),J0))}if(all.join()!=straight.join())throw Error([p,a,K,r]);return {all,smith:all.slice(1).map((x,i)=>x-all[i]),corners}}

let tests=0;
for(const p of [2,3,5,7,11])for(const a of [1,2])
for(let K=1;K<=14;K++)for(let r=1;r<=6;r++){run(p,a,K,r);tests++}
console.log(tests); // 840
for(const p of [2,3,5,7,11])for(const m of [1,2,3])
for(const a of [1,2,3])for(let r=1;r<=Math.min(6,p);r++){
 const K=p**m, actual=run(p,a,K,r).all;
 for(let s=0;s<=r;s++){
  const expected=a*s*K+Math.min(...Array.from(
   {length:Math.min(s,r-s)+1},(_,d)=>m*d-a*d*(r-d)));
  if(actual[s]!==expected)throw Error([p,m,a,r,s]);
 }
}
console.log(run(5,1,125,5));
```

**Transfer boundary.** This gives exact loss once the common source, intrinsic endpoint, and binomial multiplier have been identified. An ambient embedding that erases those digits cannot certify that the intrinsic loss is zero. In particular no identification of the selected Chapter 15 mixed cuts with this one-coordinate model is asserted.

## Named endpoint: when the same Ferrers bank survives

Measure the target through the *specified* diagonal embedding
diag(p^{e_0},…,p^{e_(r−1)}) in the basis where multiplication by g
is the lower shift. This is an extra hypothesis about named basis
vectors, not knowledge of the embedding's Smith spectrum alone.
If e_0≤…≤e_(r−1), the same first-s-column minors generate the
determinantal ideal of the measured map. Modify the displayed A_s
formula by adding Σ_(u=1)^s e_(λ'_u+s−u) to the cost of λ.

Indeed, for the skew minor with row shape λ, the added valuation is
Σ_(u=1)^s e_(λ'_u+s−u). Each straight term in its expansion has
ν⊆λ, so its row valuation is at most that of the original skew minor.
The difference is nonnegative and can be absorbed into its integral
coefficient. The reverse containment again holds since the straight
terms occur among the minors. For the dual map the order of the named
basis must be reversed to put its shift in lower form.

In the opposite orientation the claim can fail already for r=2,
a=1 and K=p². Compare the endpoint weights (0,1) and (1,0), both
having the same Smith spectrum. With weights (1,0), the first column
has minimum valuation K+1, whereas the second column contains a
diagonal entry of valuation K. At precision K+1 the full measured
map sees a digit which its first column misses. This is the elementary
orientation effect behind [Cauchy's named-endpoint check](https://github.com/eliottcassidy2000/math/blob/93c046bcf7001494631446ff80139b69e2581920/research/cauchy-bsd-weighted-ordinary-last-block-named-endpoint.md);
it holds beyond the single surviving term in the last block.
