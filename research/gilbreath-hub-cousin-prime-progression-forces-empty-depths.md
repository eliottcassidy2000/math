# Cousin primes force arbitrarily late candidate holes in the hub depth language

The [slack ordering theorem](https://github.com/eliottcassidy2000/math/blob/51ad372152594e100dd1103086a8b38aa8f73f8b/research/gilbreath-hub-sparse-near-threshold-prime-bank.md) proves density-one viability; the [critical-pair sieve](https://github.com/eliottcassidy2000/math/blob/c0632e1780197da7a82b24fd6a117f0afa77c15f/research/gilbreath-hub-critical-prime-collisions-log-square.md) bounds how often the remaining collisions can occur. Here is an explicit converse mechanism. For every integer u≥1, if
```
q=15013+30030u,   p=15017+30030u
```
are both prime, then the full individually permissive hub bank at depth
```
m=548+1098u
```
is **empty**. The pair is admissible as two linear forms, so Dickson implies infinitely many empty depths in this progression, even though almost every depth is nonempty. For example u=6 gives the actual primes **195193 and 195197**, and an unconditional empty depth **7136**. These are primes of the wheel guards, not primes in a realized gap run.

## Exact thresholds and the two mirror collisions

Write t=3u+1. Then q=5003+10010t, p=5007+10010t and m=182+366t. Put M=10010 and use the [physical divided-offset census](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). The inverse prime classes modulo M are respectively 7507 and 2503. For both classes the largest k-gap is **366**, uniquely, and the runner-up is **270**. Their unique winning consecutive marks, in coordinates (k,o), are
```
p: (6630,3250) → (6996,3982)
q: (3014,3982) → (3380,3250).
```
For r_o=(kp−o)/M the largest forbidden-to-forbidden gap therefore has length (366p−732)/M for p, and (366q+732)/M for q. Both are exactly m+1. No other gap can overtake it for these p and q: the slope difference is at least 96 and the absolute bounded offset correction is less than 2M in the numerator. Thus both primes are individually permissive at exactly m, and each has exactly one eligible starting macro-index at this depth: one step after its left mark.

At optional endpoint offset o' in the same gap, write d=k_(o')−k_left. Its slot index counted from zero is
```
j = (d·prime + o_left − o')/M − 1.
```
At the **first ternary block**, endpoint 3542 permits only alternative 2, while 3690 permits only alternative 0 (indices within the archived block order). At p, offset 3542 has d=146; at q, offset 3690 also has d=146. Their slot expressions agree identically:
```
p slot from 3542 = q slot from 3690 = 146t+72.
```
The other two assignments swap the roles: p at 3690 and q at 3542 both land at 220t+109, in the same first ternary block, and again demand opposite alternatives. Both slots lie within 0,…,m−1. Either collision alone is a literal joint veto after the start phases have already been fixed. The prime shifts are coherent by CRT, but there is no common physical word.

## Arithmetic consequence

Both forms are primitive and coprime to every prime dividing 30030 at every u. At any other prime, at most two u-classes are forbidden; that prime is greater than two, so a free class exists. This verifies the standard admissibility hypothesis of Dickson for the pair. Note that q≡1 (mod 3), so q+2 is a multiple of 3. When the pair is prime, it is a consecutive gap-four pair, not merely a pair with a potential intervening prime. The reduction runs from such guard pairs to empty wheel depths, not conversely.

The distinctive feature is an exact equality of **slot slopes and carries**. The offset differences 3250−3542 and 3982−3690 are −292 and +292; the prime difference 4 contributes 146·4=584, exactly making up the collision. For the second collision 220·4=880 similarly cancels the opposite offsets. This uses the same mechanics as the [signed seam carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/gilbreath-symmetric-edge-return-gauge.md), the [prime-class near-threshold interval](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/gilbreath-hub-density-one-from-slack-order.md), and the [minimal shared-word guard test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/gilbreath-hub-minimum-banks-decision-diagrams.md). A repeated modular residue alone would not force a collision at the same physical return.

## Replay

Regenerate blocks in the published hub order. Verify the finite geometry, then evaluate the exact affine slot formula. Nothing in the finite replay assumes Dickson.
```js
const M=10010,os=[...new Set(blocks.flatMap(B=>B[0].filter(o=>B.every(L=>L.includes(o)))))].map(o=>o/6);
const x=blocks.find(B=>B.length>1).map(L=>L.map(t=>t/6));
const ok=t=>x.flatMap((L,i)=>L.includes(t)?[]:[i]);
if(ok(3542).join()!=="2"||ok(3690).join()!=="0")throw Error("alternatives");
for(const [a,k,o,l,y] of [[2503,6630,3250,6996,3982],[7507,3014,3982,3380,3250]]){
 const A=os.filter(x=>x<M).map(o=>[a*o%M,o]).sort((x,y)=>x[0]-y[0]);A.push([M,M]);
 const R=A.slice(1).map(([L,Y],i)=>[L-A[i][0],A[i][0],A[i][1],L,Y]).sort((a,b)=>b[0]-a[0]);
 if(JSON.stringify(R[0])!==JSON.stringify([366,k,o,l,y])||R[1][0]!==270)throw Error("winning marks");
}
const primality=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(i=>n%i);
if(!primality(195193)||!primality(195197))throw Error("cousin witness");
for(const u of [1,6,100]){
 const t=3*u+1,p=5007+M*t,q=5003+M*t,m=182+366*t;
 if((366*p-732)/M-1!==m||(366*q+732)/M-1!==m)throw Error("threshold");
 const j=(a,p,k,o,z)=>((a*z%M-k)*p+o-z)/M-1;
 if(j(2503,p,6630,3250,3542)!==146*t+72||j(7507,q,3014,3982,3690)!==146*t+72||
    j(2503,p,6630,3250,3690)!==220*t+109||j(7507,q,3014,3982,3542)!==220*t+109)throw Error("slots");
}
```
