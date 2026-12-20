# Two Pascal-invisible spikes can jointly heat a depth-201 cone

[Littlewood's depth-127 one-spike result](https://github.com/eliottcassidy2000/math/blob/d561184f90dd8ca10ee05f21181bbf9e3c8c6cc2/research/littlewood-gilbreath-one-uncapped-spike-last-unbounded-depth.md) and [Shannon's exact 74-gap fence](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) put limits on what an isolated unbounded half-gap can do. There is an all-wheel admissible depth-201 cone with two unbounded half-gaps, all other ordinary gaps at most 10, whose apex is **2H+68,162** for arbitrarily large H. Neither spike can give a nonzero coefficient at that apex by itself. This disproves a superposition of the isolated Rule 90 tests for multi-source cooling; it does not prove these words can occur on consecutive primes.

## Construct one common wheel witness

Let W be the first of Shannon's three 74-gap words, u its first 57 gaps, and v its first 69 gaps. For H a sufficiently large multiple of the product of the odd primes through 203, use the positive normalized input

    (u, 9H−sum(u), v, H−sum(v), W).

The starts of the three bounded blocks are at half-offsets 0,9H,10H. At each odd prime through 203, the union of their marked residues therefore equals the proper residue set of W: the other two are prefixes. Larger primes cannot be covered by the 203 marked positions. Ordinary offsets are twice the half-offsets, so they pass 2 as well. These are two uncapped gaps, at zero-based positions 57 and 127, in a 202-gap word.

## The joint slope is not the sum of the individual ones

For a single variable spike against fixed bounded entries, its eventual slope is obtained by applying the same absolute-difference stencil to a single binary 1. This is the Rule 90/Pascal coefficient. Here neither 57 nor 127 is a bitwise submask of 201, so both single-spike slopes are zero. The two-spike leading coefficients instead start at 9 and 1; their interactions are integer differences, not XOR. Applying D 201 times to the leading-coefficient array gives 2.

Retaining the intercept as well, each cell is a pair (s,b) standing for sH+b. Subtract neighboring pairs and choose the sign lexicographically by slope and then intercept. This gives the exact affine branch once H exceeds every local absolute intercept/slope ratio where slope is nonzero. The direct replay below gives the apex (2,68162) with sufficient H≥207724. All allowed H from the wheel construction can be chosen beyond this bound. No estimate of the *maximal* depth for two uncapped gaps is asserted.

This obstruction suggests that a multiple-spike proof needs to retain pair interactions after the [one-spike shared-ancestry seam](https://github.com/eliottcassidy2000/math/blob/dda66b051a108daa4b1799955c8db732decf765a/research/kaczynski-gilbreath-sparse-hot-row-merge-clock.md), not simply superpose the two single-source tests. It is another instance of the [named overlap in signed staircases](https://github.com/eliottcassidy2000/math/blob/7e22ee3a26e1f02d4175c52243edb7fac3c8a493/research/erdos-gilbreath-signed-slope-first-holes-ferrers-toggle.md): the list of individual allowable reads is not the allowable joint read.

```js
const W=[..."32432123454234512435343533421215151354323342454321245334353454515121231321"].map(Number);
const sums=a=>a.reduce((s,x)=>s+x,0), u=W.slice(0,57),v=W.slice(0,69);
const rows=[...u.map(x=>[0,BigInt(x)]),[9,-BigInt(sums(u))],...v.map(x=>[0,BigInt(x)]),[1,-BigInt(sums(v))],...W.map(x=>[0,BigInt(x)])];
function affine(B){let m=0n;B=B.map(v=>v.slice());
 while(B.length>1)B=B.slice(1).map(([s,a],i)=>{
  const [l,b]=B[i],q=s-l,c=a-b;
  if(q){const z=(c<0n?-c:c)/BigInt(Math.abs(q));if(z>m)m=z;}
  return q<0||q===0&&c<0n?[-q,-c]:[q,c];
 });
 return {s:B[0][0],b:B[0][1],safe:m+1n};
}
const x=affine(rows);
const y=affine(rows.map(([s,b],i)=>[i===57?9:0,i===127?0n:b]));
const z=affine(rows.map(([s,b],i)=>[i===127?1:0,i===57?0n:b]));

if(W.length!==74||rows.length!==202||x.s!==2||x.b!==68162n||x.safe!==207724n||y.s||z.s)throw Error("affine");
if((57&201)===57||(127&201)===127)throw Error("Pascal");
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const offsets=[0];for(const a of W)offsets.push(offsets.at(-1)+a);
for(let p=3;p<=203;p+=2)if(prime(p)&&new Set(offsets.map(a=>a%p)).size===p)throw Error(p);
```
