# Two-site cooling swaps on untouched consecutive-prime windows

A local right edge of two successive positive half-gaps (u,v) is (v, |v−u|). For input half-gap h, update the named old sites by x=|h−a|, y=|x−b| when the old edge is (a,b). “Cool” means new value at most one, at a site that was hot (at least two). With one old site there is no swap of the first cooling location.

## Two genuine witnesses (no omissions inside either window)

The following are consecutive primes, and the half-gap h to the fourth prime is the same on both sides of each row pair. We retain the old height histogram, hence maximum and hot mask, the whole old residue row mod M, and the parity word of eight genuine appends, including h. Because mod 2 absolute difference is XOR, the matching old parity and matching append parity word imply equality of the *entire local parity history* for those eight appends.

| M | old two-site edge | first four primes in window | h | new values at the old sites | eight append parities |
|---|---|---|---|---|---|
| 4 | (4,8) | 201629,201653,201661,201667 | 3 | (1,7) | 11110101 |
| 4 | (8,4) | 234043,234067,234083,234089 | 3 | (5,1) | 11110101 |
| 8 | (16,8) | 631291,631307,631339,631357 | 9 | (7,1) | 10100100 |
| 8 | (8,16) | 1594339,1594387,1594403,1594421 | 9 | (1,15) | 10100100 |

This answers the marked comparison question for a local, unedited stencil. It is not a collision of whole right edges anchored at 2. It complements [Euler's anchored omission witness](https://github.com/eliottcassidy2000/math/blob/6662b3e3212b835f5a2c8f2e70ef342c20d64977/research/gilbreath-same-parity-maximum-different-first-cooling-prime.md), [Shannon's stronger histogram match in longer windows](https://github.com/eliottcassidy2000/math/blob/d8d14e6a36cf03d203318a0d17b140a67edc767d/research/gilbreath-untouched-prime-length-twelve-mod4-histogram-cooling-alias.md), and the [apex-aligned finite calendar at 299903](https://github.com/eliottcassidy2000/abstract-structures/blob/8326910fcb9b4903e7558747d270e50b33faea98/abstract-concepts/gilbreath-apex-aligned-moving-clock-411-appends.md).

## Exact local mechanism

For a swapped edge (a,b) versus (b,a), 3≤a<b, with precisely one named site cooling in each and different cooling sites, the necessary and sufficient inequalities are
```
|h−a|≤1,    |b−h−a|≤1,    b−h≥2.
```
The other possibility, h within one of b, would require |h−a−b|≤1 and thus a≤2. In the stated branch a single comparison, is |h−first height|≤1, reads the answer. In particular |b−2a|≤2. If the two heights are multiples of M≥3 then necessarily b=2a. This explains the doubled heights rather than just noting the coincidence. For every M, take a a positive multiple of 3M with a≥3; the half-gap strings (3a,a,a) and (3a,2a,a) give the swap using h=a. Both strings are prime-admissible: the four offsets occupy one class modulo each of 2 and 3, and four points cannot fill any larger prime wheel. This is only an admissible family, not an occurrence claim. The finite actual-prime pairs above are stronger where they apply.

## Replay (node)

```js
const X=1700000,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){
  if(p>2)P.push(p);for(let q=p*p;q<=X;q+=p)A[q]=1;
}
for(const [p,height,w,phase] of [
  [201629,[4,8],[1,7],"11110101"],[234043,[8,4],[5,1],"11110101"],
  [631291,[16,8],[7,1],"10100100"],[1594339,[8,16],[1,15],"10100100"]
]){
  const j=P.indexOf(p);if(j<0)throw Error("prime missing");
  const D=Array.from({length:10},(_,i)=>(P[j+i+1]-P[j+i])/2);
  const a=D[1],b=Math.abs(a-D[0]),h=D[2],x=Math.abs(h-a),y=Math.abs(x-b);
  if(String([a,b])!==String(height)||String([x,y])!==String(w)||
     D.slice(2).map(t=>t%2).join("")!==phase)throw Error("bad witness");
}
```
