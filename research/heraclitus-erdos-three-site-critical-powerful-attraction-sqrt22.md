# Three-site square-powerful attraction: sharp common-scale law and a two-rung prime budget

2026-12-22. Extends [Hadamard's square/square CRT seam](https://github.com/eliottcassidy2000/math/commit/1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56) and the [two-site exact Euler correction](https://github.com/eliottcassidy2000/math/commit/6ecc001aa4a296bc5baf04c472bd58cbc7e8315f). This is a new three-site limiting CRT moment, not a pointwise bound for Erdos #367, nor does it assume a uniform moving-offset tail transfer.

Let w_p(j)=1 for j=0,1 and p^(j/2) for j>=2. Set M_p=E[w_p(v_p(x))]=1+1/p+1/p^(3/2)-1/p² for Haar x in Z_p. For distinct offsets 0<d<e<=X, define

    A_3(d,e)=product_p J_p(d,e)/M_p³,
    J_p(d,e)=E[w_p(v_p(x)) w_p(v_p(x+d)) w_p(v_p(x+e))].

Each local moment is finite because the three roots are distinct. For p² not dividing any pair difference, J_p=1+3(M_p-1), so the product converges absolutely (the normalized factor is 1+O(p^-2)).

**Theorem.** Writing L=log X, as X tends to infinity,

    log max_(0<d<e<=X) A_3(d,e)
       = L/2 + (sqrt(22)+o(1)) sqrt(L)/log L.

In particular the optimal common scale is power-sized, unlike the two-site subpower law. Offsets d=g,e=2g suffice to attain the full displayed expansion. The optimal prime inventory to the displayed accuracy uses a squared primorial through 9L/22, and upgrades primes through 2L/11 to cubes. Higher powers improve only a lower-order term (except for the bounded adjustment to g described below).

## Exact local triangle

Put q=sqrt(p), h=min(v_p(d),v_p(e),v_p(e-d)), k=max of those three, δ=k-h. The ultrametric triangle has depths (h,h,k). For h>=2, the exact local answer is

    J_p = q^h [δ+1 + 4/q + (1-δ)/p] - q - p^-2.     (1)

Proof: common shells below h contribute
    1-p^-2+(1-1/p) sum_(j=2)^(h-1) q^j
      = q^h(1/q+1/p)-q-p^-2.
At depth h if δ=0 the three leaves split, and the h-ball contributes q^h(1+3/q). Each isolated leaf has conditional own multiplier q(1+1/q), with measure p^(-h-1). If δ>0 there are p-2 unoccupied child classes, one isolated leaf, and one shared pair. The pair remains joined for δ-1 more levels: each additional shell pays q^h(1-1/p), and its terminal two-way split contributes q^h(1+2/q). Thus both cases give q^h[δ+1+3/q-δ/p] at or above h. The sum is (1). The δ=0 configuration is of course absent at p=2.

For h<=1 the third site's nontrivial valuations are disjoint from those of any higher pair. If k<=1 the factor is 1+3(M_p-1). If k>=2 it is J_2(k)+M_p-1 with
    J_2(k)=k-(k-2)/p+2/q-p^-2,
the prior two-site exact factor.

The attached replay sums literal residue classes modulo p^(k+1), replacing the unique deep-leaf tail by its exact geometric expectation. All 49 fixtures pass in Q(sqrt(p)) with integer numerators, for p=2,3,5,7 and h<=3,k<=4 (all three split at 2 excluded). The proof is all-depth.

## Pricing the independent tail versus the common scale

Let g=gcd(d,e). At every prime h=v_p(g) and the three coprime reduced differences d/g,e/g,(e-d)/g are pairwise coprime, so δ=v_p(D') where D'=d e(e-d)/g³. This is important: the three high tails cannot be charged independently at the same prime.

For h>=2, (1) and positivity show
    J_p(h,k) <= (δ+1) J_p(h,h).
Here J_p(h,h) is the formal balanced expression even at p=2. For h<=1,k<=1 the normalized factor <=1. If h<=1,k>=2 then J_2(k)+M_p-1 <= (δ+1)^2. For h=0 this follows immediately from J_2(k)<=k+2 and M_p<=2; for h=1 and k>=3 use k+3<=k², and k=2 follows directly from 2/q +M_p-1-p^-2<2 (check p=2 separately and p>=3 by bounds 2/sqrt3+1/3+1/(3 sqrt3)<2). Hence always bound the extra tail by (δ+1)^2.

The balanced factor obeys uniformly
    log(J_p(h,h)/M_p³) - (h/2)log p
       = 3/sqrt(p)+O(1/p), h=2,
       = 4/sqrt(p)+O(1/p), h>=3.
The distinction comes from the subtractive q term in (1); it costs a full 1/sqrt(p) at the square rung but only O(1/p) one rung higher. The O(1/p) sum is O(log L) even by splitting primes at L and using the elementary harmonic bound. Primes of exponent one cost height without earning a correction.

The exact tail product is bounded by τ(D')², where D' <= (X/g)^3. The standard divisor bound τ(n)^2<=C_ε n^ε, say ε=1/12, makes it at most C (X/g)^(1/4). Therefore

    log A_3(d,e) <= L/2 -(1/4)log(X/g)
       + 3 sum_(p²|g) p^-1/2 + sum_(p³|g) p^-1/2 + O(log L).

This reduces the maximal-order question to an ordinary two-rung separable resource budget. In particular splitting height among the three difference tails cannot increase the leading or first correction terms.

## Exact limiting budget constant

Let Y=9L/22. Price at λ=3/(2 sqrt(Y) log Y). For a prime p the square package has cost 2log p and gain 3/sqrt p; the cubic upgrade has cost log p and gain 1/sqrt p. In the relaxed Lagrange calculation the first is chosen exactly for p<=Y; the upgrade chosen exactly for p<=Z with sqrt(Z)log Z=1/λ, so Z~4Y/9=2L/11. Any upgrade already has its square package. The total price cost is 2θ(Y)+θ(Z)=(1+o(1))L, and the total gain by partial summation of PNT is

    (6 sqrt(Y)+2 sqrt(Z))/log Y + o(sqrt(L)/log L)
      = (sqrt(22)+o(1)) sqrt(L)/log L.

The dual upper gap λ(L-C) is lower order. For the lower bound reduce Y and Z by a common 1-o(1) factor so the integer prime product costs at most L-log 4. Then multiply by a suitable power of 2 to get X/4<g<=X/2, and take (d,e)=(g,2g). Every odd prime dividing g has k=h; every other odd prime has a universal nonattractive factor, whose product is bounded below by a positive absolute constant. At p=2, h>=2 and δ=1 gives a normalized factor comparable to 2^(h/2) by (1). Thus the lower and upper displayed orders match, including the sharp sqrt(22). This proof also gives a weighted support principle: at this correction order, the smaller primes warrant a cubic upgrade, while the newly affordable large primes should enter only squared.

## Distinct older mechanisms

- [S11 / HYP-5157 lonely-runner window atom calculus](https://github.com/eliottcassidy2000/math/blob/695f583590dbf8a02034f6deb77c59acd3729bd2/07-reflections/the-u-average-kills-the-pair-layer-the-tail-floor-is-degree-3-monad-S11.md): u-averaging erases the pair shape and the first gcd-sensitive atom is triple. Here changing from two to three marks similarly introduces a new power-scale term, but it is not the same measure or a transfer of LRC's conjecture.
- [Five-site Pascal gap staircase](https://github.com/eliottcassidy2000/math/blob/55355d5a2371e0d488a5413b161dda30f5386379/research/hadamard-pascal-five-site-uniform-prime-power-staircase.md): bounded pairwise gcds force one large valuation rather than three independent high valuations. Here dividing out g makes the three differences exactly pairwise coprime, yielding δ=v_p(D') with no bounded leakage.
- [Marked Newton valuation-tree jets](https://github.com/eliottcassidy2000/math/blob/9dd6369758607a8157917c5b4d36d3fd1544cf16/05-knowledge/results/harmonic_mixed_frobenius_jets_arbitrary_valuation_tree_20261210.md): retain the shared tree rather than just a maximum gap. Here h is the common trunk and δ the sole deeper fork, and (1) is the exact weighting of that tree. This does not transfer the jet Smith conclusion.

## Exact replay
Run as a JavaScript function body. The sum of local expectations is evaluated with integer numerators in Q(sqrt(p)), not floating arithmetic.
```js
function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function w(j,p){return j<2?[1n,0n]:j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}function qpow(j,p){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}function v(n,p,m){let k=0;while(k<m&&n%p===0n){n/=p;k++}return k}let count=0;for(let p of [2n,3n,5n,7n])for(let h=0;h<=3;h++)for(let k=Math.max(1,h);k<=4;k++){if(p===2n&&h===k)continue;let d=p**BigInt(h),e=d+p**BigInt(k),mod=p**BigInt(k+1),S=[0n,0n];for(let x=0n;x<mod;x++){let z=[1n,0n];for(let a of [0n,d,e]){let j=v(x+a,p,k+1);if(j===k+1){if(j===1){/* expectation conditional v>=1: (p-1)/p + sum(v>=2) weights */ let c=[p*p, p]; c=add(c,[-p,0n]);/* easier handle k=0 separately outside */ throw Error("k0")};z=mul(z,add(qpow(j,p),qpow(j-1,p)),p)}else z=mul(z,w(j,p),p)}S=add(S,z)}let actual=scale(S,p*p),f;if(h>=2){let delta=BigInt(k-h);f=mul(qpow(h,p),[(delta+1n)*p*p+(1n-delta)*p,4n*p],p);f=add(f,[-1n,-p*p])}else if(k>=2){f=[BigInt(k)*p*p-BigInt(k-2)*p+p-2n,2n*p+1n]}else{f=[p*p+3n*p-3n,3n]}if(actual.join()!==scale(f,mod).join())throw Error([String(p),h,k,actual,scale(f,mod)]);count++}return count;
```
