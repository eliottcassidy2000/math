# An odd quartic payment needs at least sixteen distinct flips

Strengthen [the eight-flip parity obstruction](https://github.com/eliottcassidy2000/math/blob/edadc483d706d0987ecb55cf07499a259937b72c/research/gilbreath-eight-flip-quartic-resonance-parity.md). Suppose two same-size integer lists have equal first, second and third power sums. If their common length is at most seven, their fourth binomial moments always differ by an even integer. Thus an odd frozen quartic correction needs **at least sixteen flips**, independent of placement or slab restrictions. This is a lower bound, not a sixteen-flip construction.

Use 24·binom(x,4)=x⁴−6x³+11x²−6x. Given exact equality in the lower moments, an odd fourth binomial difference would give fourth-power difference ≡8 mod16. It therefore suffices to show that first-through-third power sums modulo 16, plus the common length, determine the fourth power sum modulo 16 for lengths ≤7. The exact modular replay below does so over nondecreasing residue lists, allowing repeats because distinct physical slots may collide modulo 16. Lists of length fewer than seven may alternatively be padded with zeros on both sides. At length eight the modular prediction fails; that is not an integral realization.

```js
function certainty(M,n){const a=new Uint8Array(M**3);let cnt=0,conf=0;
function rec(i,k,s,q,c,v){if(!k){cnt++;const p=s%M+M*(q%M+M*(c%M)),r=v%16+1;if(a[p]&&a[p]!==r)conf++;else a[p]=r;return;}for(let j=i;j<M;j++)rec(j,k-1,s+j,q+j*j,c+j**3,v+j**4);}
rec(0,n,0,0,0,0);return [M,n,cnt,conf];}
for(let n=4;n<=8;n++){
 const r=certainty(16,n);
 const count=[3876,15504,54264,170544,490314][n-4];
 if(r[2]!==count||r[3]!==(n===8?809:0))throw Error(JSON.stringify(r));
}
```
