# A degree-two cycle merge hides from every lower-order rooted selector count

The [rook/Shrikhande selector example](https://github.com/eliottcassidy2000/math/blob/64cad8b2f313fbbc01e0b213aaf28999e5819c7d/research/gilbreath-finite-selector-clique-readout-ladder.md) first splits at four omissions. A cycle merge makes this happen at **any prescribed order m≥3**, with a single exact term for the signed difference. It is an application of the user's odd/even degree-two cycle theme to the [fixed-quota physical omission model](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md).

Use either two disjoint forbidden m-cycles or one forbidden 2m-cycle on the same 2m core sites. Replace each site by a clique of L named reads, and every original forbidden edge by the complete bipartite graph between its clusters. Total core size is K=2mL. The forbidden cores are vertex-transitive and (3L−1)-regular; all extra reads outside the core are unconstrained.

**Exact statement.** Both cores have identical allowed-j counts at every named root for all j<m. Their fixed-quota rebuild probabilities, in order (two cycles) minus (one cycle), differ by

    2(-L)^m binom(N−2mL,r−m) / binom(N,r).

Thus splitting one long cycle into two short cycles helps if m is even, and hurts if m is odd, whenever the quota samples this layer. The sign is not captured by regularity, root counts through order m−1, or an unsigned edit count.

**Proof.** An allowed omission set is independent in the forbidden graph. Let C_n(z) be the cycle independence polynomial. The two-state transfer along a cycle is [[1,z],[1,0]]: a chosen next site contributes z unless its predecessor was chosen. Its trace at power n is C_n(z), hence C_n(z)=u^n+v^n where u+v=1 and uv=−z. Therefore

    C_m(z)^2 − C_(2m)(z) = 2(uv)^m = 2(−z)^m.

A clique cluster permits at most one omitted read, with L choices, so substitute Lz for z. Transitivity shows the rooted count for independent j-sets is j times the total divided by 2mL, for every core root. Multiply by (1+z)^(N−2mL) for outside reads and extract coefficient r. This also identifies the exact named-root count gap at the first visible order: (−L)^m/L.

**Critical window.** Fix m, with r/√N→ρ>0 and L/√N→ℓ>0. Requiring m specific reads and no further core read gives the limit

    2(−1)^m (ρℓ)^m exp(−2mρℓ).

In particular it does not vanish as N grows, even though the two graphs agree on all lower-order rooted counts. At expected core hit count μ=2mρℓ the absolute limit is 2e^(−μ)(μ/(2m))^m, maximized at μ=m. In contrast to the [fourth-order matching-overlap example](https://github.com/eliottcassidy2000/math/blob/9df3562ea0f8b7674e1229760ca93eb8d60f532b/research/littlewood-selector-matching-overlap-fourth-order-fixed-quota.md), here each clustered edit has macroscopic influence at its first visible order.

This is a finite observer construction, not a prime-gap assertion. It complements the [Pascal toll correlation threshold](https://github.com/eliottcassidy2000/math/blob/fbef9de209183b7a1f3263ecaefa0210470de51c/research/littlewood-gilbreath-pascal-toll-exact-correlation-order.md): there it is low-order *raw parities* that can all agree while a prescribed boundary event differs; here it is low-order *rooted compatible subset counts*. Neither implies an arithmetic obstruction without a transfer to actual consecutive primes.

## Exhaustive check

```js
function audit(m,L){
 const n=2*m*L;
 function I(cycles){
  const A=Array(n).fill(0n);let base=0;
  function join(i,j){A[i]|=1n<<BigInt(j);A[j]|=1n<<BigInt(i);}
  for(let ell of cycles){for(let i=0;i<ell;i++)for(let a=0;a<L;a++){
   for(let b=a+1;b<L;b++)join((base+i)*L+a,(base+i)*L+b);
   for(let b=0;b<L;b++)join((base+i)*L+a,(base+(i+1)%ell)*L+b);
  }base+=ell;}
  const h=Array(n+1).fill(0);const roots=Array.from({length:n},()=>Array(n+1).fill(0));
  function add(j,S,k){if(j===n){h[k]++;for(const i of S)roots[i][k]++;return;}add(j+1,S,k);
   if(!S.some(i=>A[j]&(1n<<BigInt(i))))add(j+1,[...S,j],k+1);
  }add(0,[],0);return {h,roots};
 }
 const a=I([m,m]),b=I([2*m]);const d=a.h.map((x,j)=>x-b.h[j]);
 if(d.some((v,j)=>v!==((j===m)?2*(-L)**m:0)))throw Error([m,L,d]);
 for(let v=0;v<n;v++)for(let j=0;j<m;j++)if(a.roots[v][j]!==b.roots[v][j])throw Error("root");
 return {m,L,d:d[m]};
}

console.log([[3,1],[4,1],[5,1],[6,1],[3,2],[4,2],[3,3],[4,3]].map(([m,L])=>audit(m,L)));
```
