# Exact section radius for synchronized Paley cuts

The [moving-cut tower](https://github.com/eliottcassidy2000/math/commit/4d28cfed2b3350099ea3593c6902f6ef3ed892ae) exists even when particular residue marks do not lift. The simple value test uses only the valuation of the Teichmüller evaluation. A two-arc calculation makes the exact section radius smaller and sharp in concrete Paley examples. It tests unramified sections, separately from [arc-equivariant Frobenius obstructions](https://github.com/eliottcassidy2000/math/blob/482d1ce86190d2e5ef5e1fed2a5b6e7541891f26/research/paley_marked_path_frobenius_carry_and_equivariance_20261212.md) and from ramified points or self-maps.

## Sharp two-coordinate criterion

Let P be an integral multi-affine polynomial and let v=v_p(P(1))≥1 be finite. Assume every first partial derivative at 1 is divisible by p^v. If a point has X_e≡1 mod p^t for every coordinate, where t≥1 and 2t>v, then P(X)≡P(1) mod p^(v+1). Indeed the linear terms are divisible by p^(v+t), and all other translated monomials have degree at least two and are divisible by p^(2t). Thus that ball has no zero, already modulo p^(v+1).

Conversely assume some mixed derivative C=∂_e∂_fP(1) is a unit mod p. For any t≥1 with 2t≤v, leave all other coordinates 1 and set
```text
X_e = 1 + p^t,
X_f = 1 − (P(1) + p^t D_e)/(D_f + p^t C),
D_i = ∂_i P(1).
```
This solves P=0 exactly by multi-affinity. The denominator has valuation t since t<v and C is a unit. The numerator has valuation v. Thus the second change has valuation v−t≥t. Both coordinates are p-adic units, rational when P is integral. This proves the largest synchronized congruence radius in digit depth is floor(v/2), with no residue section at all if v=1.

For an arc-transitive tournament the first derivative at 1 is 2H/q, so the derivative condition holds for odd p≠q. For the 3-power moving cuts D_(3^h), a residue-one section exists exactly when h+1≤floor(v/2): cubing to height h maps the original residue-one ball onto the ball mod 3^(h+1), by the 3-adic logarithm. More generally use the image depth appropriate to the chosen prime, including the separate dyadic image law.

## Two exact Paley certificates

On both boards choose arcs e=(0→1), f=(1→2). The mixed derivative counts paths through the ordered block (0,1,2). Contracting that block leaves ordinary directed-block Hamilton paths: connect blocks only if the last vertex of the first has an arc to the first vertex of the second. Subset dynamic programming gives:

- **Paley(7):** H=189, D=54, C=23, so v_3(H)=3. Keeping every other weight at 1, the weights (4, −76/41) give a rational section over the all-one residue of D_1. Yet D_3, and every deeper 3-power cut, has no section there even mod 81.
- **Paley(19):** H=1,172,695,746,915, D=123,441,657,570, C=11,647,459,777, so v_3(H)=2. The weights (4, −461545560908/52794678967) give a rational section of D_1 with the same residue. D_3 and every deeper cut already fail mod 27.

These examples distinguish a real rational section of the original cut from flat transport of that cut and from the eventual existence of sections through the tower. A residue may survive the value-only test through several powers of p without extending even one step as an integral section.

## Exact mixed-coefficient replay

Subset entries fit in unsigned 64 bits (at most 17! for these contractions).

```js
function count(q,block){
const parts=[block,...Array.from({length:q},(_,n)=>n).filter(n=>!block.includes(n)).map(n=>[n])];
const n=parts.length,L=1<<n;
const residues=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q));
const adj=parts.map((p,i)=>parts.reduce((m,r,j)=>i!==j&&residues.has((r[0]-p.at(-1)+q)%q)?m|(1<<j):m,0));
const dp=new BigUint64Array(L*n);
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1n;
for(let k=1;k<L;k++)for(let b=k;b;b&=b-1){const i=31-Math.clz32(b&-b),v=dp[k*n+i];if(!v)continue;for(let c=adj[i]&~k;c;c&=c-1){const j=31-Math.clz32(c&-c);dp[(k|1<<j)*n+j]+=v;}}
let z=0n;for(let i=0;i<n;i++)z+=dp[(L-1)*n+i];
return String(z);
}
for (const [q,h,d,c,y,z] of [
 [7,189n,54n,23n,-76n,41n],
 [19,1172695746915n,123441657570n,11647459777n,-461545560908n,52794678967n]
]){
 if (BigInt(count(q,[0,1,2]))!==c||2n*h!==BigInt(q)*d||c%3n===0n)
   throw Error("coefficient");
 if((h+3n*d)*z+(y-z)*(d+3n*c)!==0n||z%3n===0n||(y-z)%3n!==0n)
   throw Error("section");
}
```
