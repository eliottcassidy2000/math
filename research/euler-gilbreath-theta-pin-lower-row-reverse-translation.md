# Pin the lower theta row instead: the reverse translation also costs 53

The [upper-pinned fixed-phase theta](https://github.com/eliottcassidy2000/math/blob/2c8c8c6a52a93c285aae2d3727037e879fac1627/research/hadamard-gilbreath-fixed-phase-theta-pin-actual-upper-row.md) needs guard ceiling 53 and eleven guards above 5. Pinning the three verified lower roots instead gives **the same sharp ceiling and count**:
```
93181304641   93592581661   328201591681
```
Complete the three upper tapes by translating those roots by
```
d = 473137249354312620 + 693386350578511590 n.
```
This keeps all roots in phase 271 modulo 2310, forces exact integer row additivity, and leaves 33 admissible retained forms. Dickson is still needed for the new row to be simultaneously prime.

Replacing just the pinned lower middle root by the verified fixed-phase copy 333129091951 worsens the reverse problem: its minimum ceiling is 59, with twelve primes above 5 at that ceiling. The copy is listed in the [exact lower-root scan](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md). Same phase and same tape do not determine the guard cost.

## Proof certificate

Apply the upper-pinned note's exact set-cover routine profile, replacing its target words by 3263453436,3263615436,3263435436 and adding 59 to its test primes above 5. The two lower-row inputs above give [53,11] and [59,12]. The following reproduces the attaining CRT certificate at 53:
```js
const roots=[93181304641n,93592581661n,328201591681n];
const words=['3263453436','3263615436','3263435436'];
const B=[[7,0],[43,30],[31,25],[23,7],[11,0],[29,14],[37,36],
         [41,25],[19,3],[53,7],[13,12],[2,0],[3,0],[5,0],[17,0]];
const D=473137249354312620n,M=693386350578511590n;
if(B.reduce((s,[p])=>s*BigInt(p),1n)!==M)throw Error('modulus');
for(const [p,r] of B)if(D%BigInt(p)!==BigInt(r))throw Error('phase');
for(let j=0;j<3;j++){
 const keep=new Set([0]);let x=0;
 for(const a of words[j])keep.add(x+=2*+a);
 for(let z=0;z<=78;z++){
  const hit=B.some(([p,r])=>(roots[j]+BigInt(z+r))%BigInt(p)===0n);
  if(hit===keep.has(z))throw Error('classification');
 }
}
```
For primes ≤33 and all used guards, the retained forms avoid zero and the skipped ones have divisors in the certificate. For remaining primes there are at most 33 prohibited residues. This proves admissibility. It does not assert any reverse shift that actually makes the 33 forms prime.
