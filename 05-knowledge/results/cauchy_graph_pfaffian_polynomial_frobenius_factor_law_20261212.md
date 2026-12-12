# Exact Frobenius factor law of the graph Pfaffian polynomial

[Euler's half-size F₄ dictionary](https://github.com/eliottcassidy2000/math/commit/835b14ddd7ca72dc5be8392999100af68db33f60) handles the pure nilpotent primary. The unrestricted graph has a different but still exact dictionary: its half-degree characteristic polynomial is a uniform monic polynomial multiplied by a small, explicit independent-factor correction, with a finite-size truncation. This yields its Frobenius factor-degree law without a generic-matrix heuristic.

Let A be the mod-two adjacency of a uniform labeled graph on n vertices (equivalently a uniform tournament's disagreement graph from a fixed labeled reference), and m=floor(n/2). In F₂[X] write

    det(XI−A)=X^(n mod 2) P(X)^2.

Indeed a permutation and its reversal cancel any contribution with a cycle of length at least three, leaving exactly the parity of each size of matching. For a prescribed monic p of degree m with valuations e_f at monic irreducibles f of degree d_f, put P_r(t)=∏_{i=1}^r(1−t^i). The full law is

    Pr(P=p) = 2^(−m) P_m(1/4) ∏_f P_(e_f)(4^(−d_f))^(−1).      (1)

The law is identical in orders 2m and 2m+1. It is not the ordinary F₄ characteristic-polynomial law: the primary indices are irreducibles over F₂, even when they split after extending the field.

## From the physical adjacency to primary blocks

With c the all-ones vector, d=Ac and S=A(I+ccᵀ), all positive moments cᵀ A^j c vanish by the [all-ones rank-one expansion](cauchy_mod2_all_even_adjacency_powers_marked_census_20261212.md). The determinant lemma over F₂(X) therefore gives det(XI−S)=det(XI−A): the correction is cᵀ(XI−A)⁻¹d=0 by its expansion at infinity. At even order S is a uniform symplectically alternating operator on the full 2m-space. At odd order its block on c⊥ is uniform symplectically alternating on the 2m-space, independent of the free cross vector, and removing the c-block removes one factor X. Call the uniform 2m-dimensional operator T in either case.

Distinct primary blocks of T are orthogonal by Bézout and self-adjointness. On the f-primary block, the unique lift of a root of f in F₂[T] gives the coefficient field of size q=2^d (lift through the nilpotent ideal, using f' invertible). Use the trace pairing to transfer the symplectic form Ω to a q-linear form ω by Ω(a x,y)=Tr(a ω(x,y)). Nondegeneracy follows from that of Ω; alternation of ω and of its pairing with the nilpotent part follows because Ω(x,g(T)x)=0 for every polynomial g. This last property follows from self-adjointness and alternation of Ω and Ω(·,T·) by considering even and odd powers separately.

On an f-primary of half-multiplicity e, the nilpotent chain multiplicities a_i are even. They give one symplectic orbit: split off equal-length pairs of longest chains using a partner detected by the top nonzero power of the chain, then take the orthogonal complement. The pairing between two full equal-length chains is a unit multiple of the anti-diagonal pairing, normalized by a change of cyclic generator. This is the paired-chain proof over the coefficient field, not an assumption of a common global F₄ action.

For clarity, write b_i=Σ_{k≥i} a_k, D=2e. The centralizer order over the coefficient field is

    q^((D+Σ b_i²)/2) ∏_i P_(a_i/2)(q^(−2)).

One way to count is to fix the nilpotent operator first. The balanced alternating forms have one free polynomial pairing per unordered chain pair, of dimension min of the two lengths; a chain has zero self-pairing. They are nonsingular exactly when each equal-length leading alternating form is nonsingular: on the socle paired with the chain tops, different lengths form off-diagonal triangular blocks and the leading forms form the diagonal blocks. Divide the usual module automorphism count by the number of nonsingular balanced forms, all in the one isometry class just described. The ratio gives the displayed formula.

Halving every a_i produces an ordinary nilpotent GL_e(F_(q²)) shape. The local centralizer is q^e times its ordinary centralizer. The [Fine–Herstein nilpotent count](https://scispace.com/pdf/the-probability-that-a-matrix-be-nilpotent-55cdbyli66.pdf), divided by |GL_e(F_(q²))|, thus gives a summed reciprocal centralizer q^(−3e)/P_e(q^(−2)) over the local shapes. Multiply over f and then by the full symplectic orbit numerator |Sp_(2m)(2)|. Dividing by the number 2^(m(2m−1)) of alternating operators leaves (1).

## A uniform polynomial plus a tight correction

For each i≥1 choose independent monic polynomials Y_i over F₂ with the following distribution: degree has geometric mass (1−4^(−i))4^(−i k) at k≥0, and conditional on degree k the polynomial is uniform. Almost surely all but finitely many Y_i equal 1. Put R=∏Y_i. Condition on deg R≤m and independently draw U uniform monic of degree m−deg R. Then **P has exactly the distribution of U R**.

To verify this, the weight at p under this construction is proportional to 2^(−m) times the sum over ways to split p into U,Y₁,Y₂,…, weighting Y_i by 4^(−i deg Y_i). At each f with degree d and valuation e this sum gives the coefficient of z^e in ∏_(i≥0)(1−z·4^(−id))⁻¹, which is 1/P_e(4^(−d)) by the geometric-product identity. Normalization gives (1). The total correction degree has finite mean Σ_(i≥1)1/(4^i−1), and exponentially decaying tail (its generating series is finite for |u|<4). Thus large-degree Frobenius factors arise from a uniform polynomial apart from a tight correction in the total degree.

Two consequences:

- The probability of one Frobenius orbit (P irreducible) is exactly 2^(−m) I₂(m) P_m(1/4)/(1−4^(−m)) for m≥1, where I₂ is the irreducible count. Its asymptotic is P_infty(1/4)/m, by x^(2^m)−x and Möbius inversion.
- At any fixed finite set of irreducibles the valuations converge jointly to independent variables. For a degree d prime their masses are
      Pr(e=k) = 2^(−dk) P_k(4^(−d))^(−1) ∏_(i≥0)(1−(2·4^i)^(−d)).
  Uniform U has asymptotically independent geometric valuations by division by monic products, while the correction polynomials have independent geometric valuations even before the limit, by their product-of-geometric weights. The conditioning deg R≤m becomes negligible. The factorization of P records the Frobenius orbit lengths on its distinct roots, along with multiplicities. This is a finite-field bridge, not a global absolute shtuka construction or a Gilbreath proof.

## Replay

Exhausts all labeled input graphs through seven vertices using literal matching masks, and compares the complete polynomial histogram with (1). Run with Node.

```js
const deg=x=>31-Math.clz32(x);
function div(a,b){let q=0,d=deg(b);while(a&&deg(a)>=d){let k=deg(a)-d;q^=1<<k;a^=b<<k;}return [q,a];}
function expect(n,p){
 const m=n>>1;let num=1n<<BigInt(n*(n-1)/2-m),den=1n;
 for(let j=1;j<=m;j++){let z=1n<<BigInt(2*j);num*=z-1n;den*=z;}
 for(let f=2;p!==1&&f<=p;f++){
   let e=0,q,r;while(true){[q,r]=div(p,f);if(r)break;e++;p=q;}
   for(let j=1;j<=e;j++){let z=1n<<BigInt(2*j*deg(f));num*=z;den*=z-1n;}
 }
 if(p!==1||num%den)throw Error("integer");
 return num/den;
}
function matchingMasks(n){
 const E=Array.from({length:n},()=>Array(n).fill(-1));let c=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=c++;
 const M=Array.from({length:(n>>1)+1},()=>[]);
 function gen(U,r,b){
  if(!U){M[r].push(b);return;}
  const v=31-Math.clz32(U&-U);U^=1<<v;gen(U,r,b);
  for(let X=U;X;X&=X-1){let w=31-Math.clz32(X&-X);gen(U^(1<<w),r+1,b|(1<<E[v][w]));}
 }
 gen((1<<n)-1,0,0);return [M,c];
}
for(let n=1;n<=7;n++){
 const [M,c]=matchingMasks(n),m=n>>1,counts=Array(1<<(m+1)).fill(0);
 for(let G=0;G<1<<c;G++){
  let p=1<<m;
  for(let k=1;k<=m;k++){let b=0;for(const X of M[k])if((X&G)===X)b^=1;p|=b<<(m-k);}
  counts[p]++;
 }
 for(let p=1<<m;p<1<<(m+1);p++)if(BigInt(counts[p])!==expect(n,p))throw Error([n,p,counts[p],String(expect(n,p))]);
 console.log(n,counts.slice(1<<m));
}
```
