# Every involution-hop count in a shortest signed extinction word

2026-12-22. This is an exact finite-group extension of [Lagrange's Hamilton-prefix criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md) and [Erdős's first correction](https://github.com/eliottcassidy2000/math/blob/077b68192e745a371c44b881534400b8dfc2599b/research/erdos-gilbreath-all-two-groups-even-shores-first-correction.md). The latter needs the mean number of quotient involution hops. Here the entire support is known, and equal support need not imply equal mean.

## Theorem

Let G be a nontrivial finite abelian 2-group, H=G[2], h=|H|, Q=G/H, q=|Q|, N=hq. Count the steps of order exactly two in a shortest signed one-forbidden extinction word, with oriented symbols as in Lagrange's convention. If q=1 the count is always N-1. Otherwise the possible counts are precisely all integers in the closed interval

    N/2 <= j <= N-q.

In particular the cyclic case is a singleton; no intermediate counts within the interval are missing.

Proof. Use Lagrange's bijection to an anchored permutation (p_0=0,...,p_(N-1)) with 2(p_i-p_(i-1)) in the translation stabilizer of its prefix of size i. For odd i that stabilizer is trivial, since every nonzero translation has even orbit size. This forces N/2 order-two steps. A nonzero step is order two exactly when it stays in a single H-coset. Visiting q different cosets requires at least q-1 coset changes, proving the upper bound.

A legal quotient listing exists: inductively list an index-two subgroup first and then a translated copy of its listing on the other coset. The first switch has double in the full subgroup, and subsequent stabilizers contain the translated stabilizers of the partial second coset. For the trivial quotient the assertion is immediate. For q>1 pair successive quotient shores (A,B) at positions (0,1),(2,3),... . The odd-index step in each pair is a nonzero involution in Q. If a,b are any representatives, t=2(b-a) is a nonzero vector in H and independent of the representatives. Each shore splits into h/2 disjoint t-pairs.

Within each pair of shores choose any R in {2,...,h}. Alternate R nonempty runs, starting on A, each run consisting of whole t-pairs. This is possible because ceil(R/2) and floor(R/2) do not exceed h/2. Visit every t-pair once. Inside a shore the doubled hop is zero. Between the two partial shores the doubled hop is t, which fixes every full shore and all already visited whole t-pairs. At the very start put zero first in its t-pair. Between paired blocks the prefix consists of whole shores. The preceding block may end with A instead of B; their difference is killed by doubling in Q, so the doubled hop to the next block is the same as in the original legal quotient listing. Its lift preserves the full-shore prefix. This proves legality without requiring the ordinary steps to agree with chosen representatives.

The within-block changes range independently from 1 to h-1 and there are q/2-1 additional inter-block changes. Thus the number of noninvolutory hops ranges over every integer q-1,...,N/2-1. Subtract from N-1. QED.

## Exact distribution

The support alone is insufficient for the first correction. Here are counts by j in increasing order, from an integer-only polynomial subset DP.

| G | j values | counts |
|---|---|---|
| C4 | 2 | 2 |
| C2^2 | 3 | 6 |
| C8 | 4 | 16 |
| C4 x C2 | 4..6 | 16,48,144 |
| C2^3 | 7 | 5040 |
| C16 | 8 | 2048 |
| C8 x C2 | 8..12 | 6144,18432,73728,110592,165888 |
| C4^2 | 8..12 | 6144,36864,221184,497664,497664 |
| C4 x C2^2 | 8..14 | 18432,165888,1492992,6469632,28035072,75479040,203212800 |
| C2^4 | 15 | 1307674368000 |

C8 x C2 and C4^2 have the same h=q=4 and exactly the same support, but means 677/61 and 457/41 respectively. These become different first-return coefficients when these groups are used as quotients in Erdős's formula. Every nontrivial finite abelian 2-group can occur as such a quotient by doubling each nontrivial cyclic invariant factor, with arbitrarily many additional C2 factors. The distinction is in the named recursive symmetry, not a scalar count of shores.

Replay (bit masks up to N=16):
```js
function census(mods){
 let N=mods.reduce((a,b)=>a*b,1),A=Array.from({length:N},(_,v)=>mods.map(m=>{let d=v%m;v=Math.floor(v/m);return d}));
 let enc=d=>d.reduceRight((v,x,i)=>x+mods[i]*v,0),add=A.map(a=>A.map(b=>enc(a.map((x,i)=>(x+b[i])%mods[i])))),sub=A.map(a=>A.map(b=>enc(a.map((x,i)=>(x-b[i]+mods[i])%mods[i])))),dbl=A.map((_,i)=>add[i][i]),stab=new Map();
 function st(mask){if(stab.has(mask))return stab.get(mask);let set=0;for(let q of A.keys()){let w=0;for(let i=0;i<N;i++)if(mask>>i&1)w|=1<<add[i][q];if(w===mask)set|=1<<q}stab.set(mask,set);return set}
 let S=new Map([[N,[1n]]]);
 for(let j=1;j<N;j++){let T=new Map();for(let [id,v] of S){let m=Math.floor(id/N),last=id%N,z=st(m);for(let p=0;p<N;p++)if(!(m>>p&1)){let t=dbl[sub[p][last]];if(z>>t&1){let key=(m|1<<p)*N+p,arr=T.get(key);if(!arr){arr=[];T.set(key,arr)}let k=+(t===0);for(let i=0;i<v.length;i++)if(v[i])arr[i+k]=(arr[i+k]??0n)+v[i]}}}S=T}
 let out=Array(N).fill(0n);for(let v of S.values())for(let i=0;i<v.length;i++)if(v[i])out[i]+=v[i];return out;
}
for(let a of [[4],[2,2],[8],[4,2],[2,2,2],[16],[8,2],[4,4],[4,2,2],[2,2,2,2]]){let v=census(a);console.log(a,v.map((n,j)=>n?j+":"+n:"").filter(Boolean).join(" "))}
```

## Three archive mechanisms, each with a distinct role

* [BSD secant translation torsion fibers](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/research/bsd-secant-translation-torsion-fibers-and-uniform-reduction.md): the rational bad-translate fiber is a coset of a doubling preimage. Here too doubling gives the same seam t for every lift representative, so the freedom of choosing lifts is real.
* [Session 315 paired sites and blue-line paths](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/session315_dyadic_pairing_20261113/PAIRED_SITES.md): it uses explicitly named transposed pairs instead of a scalar parity count. Here we use the named translation pairs of each H-shore as indivisible units at intershore transitions, not merely even occupancy. The involutory anti-automorphism of a tournament and a translation of G are different actions.
* [Honeycomb switch Pfaffian / skeleton torsion](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/ramanujan_honeycomb_torus_pfaffian_and_small_prime_critical_groups_20261211.md): equal optimal flip budgets can conceal differing primary critical groups (the two F=9 covers illustrate this). The analogous exact separation here is equal hop support but different first correction; this is not an assertion that the critical groups equal the signed-walk invariants.

Scope: abstract signed extinction carrier only. No uniform estimate for actual consecutive-prime differences, and no Gilbreath proof.
