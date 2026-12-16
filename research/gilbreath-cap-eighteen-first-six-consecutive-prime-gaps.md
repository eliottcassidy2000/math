# The cap-18 core occurs in six actual consecutive prime gaps

The [cap-18 phase](https://github.com/eliottcassidy2000/math/commit/4ea6c8b5110dc92e6ac44853f75d294fb5796072) asks for half-gaps (a,a+2,a+7,a+8,a,a+18), followed by constant half-gap a. [Weil's consecutive-prime scan](https://github.com/eliottcassidy2000/math/commit/d3aef8642347298e7fa2b15337c7a84cebc7c28c) stopped before any sixth gap at 10^8. [Euler's CRT search](https://github.com/eliottcassidy2000/math/commit/698fc6d7af3f2507e29af547c4ac7d20afe9d970) showed the missing interval *could* be cleared in principle for either translation, but not that the seven endpoints could all be prime. Both translations now have literal consecutive-prime witnesses:

| a | First start above 23 for this shift | Entire seven-prime packet |
| --- | ---: | --- |
| 3 | 281795713 | 281795713, 281795719, 281795729, 281795749, 281795771, 281795777, 281795819 |
| 6 | 188748799 | 188748799, 188748811, 188748827, 188748853, 188748881, 188748893, 188748941 |

The stopping rule tests primality of all marked endpoints, then checks every intervening odd position. The smaller-prime wheel is used only for necessary exclusions: a start above 23 must avoid all marked divisibility classes at the first nine primes. It avoids baking in one arbitrary CRT cover, which would force an unnecessarily large progression. The two packets themselves can be checked by the short trial-division verifier below. No assumption about prime tuples or mean prime gaps is required.

## The horizon depends on the translation

An extrapolation of either fixed shift all the way down the flat tail cannot work. The predicted marked offsets are 2ja+C_j with C_j=0,0,4,18,34,34,70,70,... . For a=3, the first eight offsets modulo 5 are 0,1,1,1,3,4,1,2. Their first seven miss 2, but the eighth finishes all five residues. A seventh consecutive gap is therefore impossible for every start above 5 at this shift, even if one drops consecutivity. The six actual gaps attain the exact horizon.

For a=6, the first nine offsets mod 5 are 0,2,3,4,2,4,2,4,1. The first eight miss 1; the ninth makes an eighth gap impossible. The other primes up to eight do not block the seven-gap prefix (check 2,3,7). Thus at this shift the infinite modular horizon is exactly seven gaps. It is not a conclusion about whether a seventh consecutive gap occurs. More generally a prime p not dividing 2a must see all residues within p points of the flat tail, regardless of the head; fixed-translation prime witnesses do not turn into infinite packets by extending the same tail.

## Replay

The first block is an unconditional short verification of the claimed packets; the second independently repeats the finite minimum search with a segmented Sieve of Eratosthenes. No probable-prime assumption is needed. Set the segment width smaller to reduce peak memory.
```js
const shifts=[0,2,7,8,0,18],cases=[[3,281795713],[6,188748799]];
function offsets(a){let m=[0];for(let b of shifts)m.push(m.at(-1)+2*(a+b));return m;}
function prime(n){if(n<2)return false;if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const [a,x] of cases){
 const m=offsets(a);for(let j=0;j<=m.at(-1);j++)
  if(prime(x+j)!==m.includes(j))throw Error([a,x,j]);
}
const wheel=[2,3,5,7,11,13,17,19,23];
for(const [a,hi] of cases){
 const M=offsets(a),span=M.at(-1),mark=Array.from({length:span+1},(_,i)=>M.includes(i));
 let R=[0],W=1;
 for(const p of wheel){
  R=R.flatMap(r=>Array.from({length:p},(_,j)=>r+j*W).filter(n=>M.every(o=>(n+o)%p)));
  W*=p;
 }
 R.sort((a,b)=>a-b);
 const small=Array.from({length:Math.floor(Math.sqrt(hi+span))-1},(_,i)=>i+2).filter(prime);
 const WIDTH=1<<22;
 let found=null;
 outer:for(let L=24;L<=hi;L+=WIDTH){
  const H=Math.min(hi,L+WIDTH-1),C=new Uint8Array(H+span-L+1);
  for(const p of small)for(let n=Math.max(p*p,Math.ceil(L/p)*p);n<=H+span;n+=p)C[n-L]=1;
  for(let k=Math.floor(L/W);k<=Math.floor(H/W);k++)for(const r of R){
   const x=k*W+r;if(x<L)continue;if(x>H)break;
   if(!M.every(o=>!C[x+o-L]))continue;
   if(mark.every((b,j)=>b===!C[x+j-L])){found=x;break outer;}
  }
 }
 if(found!==hi)throw Error([a,found,hi]);
}
```

Source-first connections: [CRT reachability versus physical height](https://github.com/eliottcassidy2000/abstract-structures/commit/0df9d47764157517cee89cdda43310f907087506) and [prime cover prices](https://github.com/eliottcassidy2000/abstract-structures/commit/da1f9f758698da5f13e6b03b9b9310604539fbc1). Lateral archive prompts were [Latin carry banks with named owners](https://github.com/eliottcassidy2000/math/commit/ef09a0ffb3e291084b4043466acac3a13ee8f489), [Golay centroid defects](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c), and [the parity-sensitive Lemoine bridge](https://github.com/eliottcassidy2000/math/commit/ef63c999473f5c3ccbd481cc17c891a2eef2cafb). They motivate keeping named endpoint ownership, marking the first failed read, and separating parity from the odd-prime checks. These are proof-design transfers, not implications between problems.

This is a finite occurrence of the proposed core and a fixed-shift endpoint obstruction. It does not settle Gilbreath's conjecture or force any limit on all translated and nonflat continuations.
