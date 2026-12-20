# Every four-gap mask hides a consecutive-prime skip at the same wheel phase

Use the four half-gap chart h_j=3+(j mod 2)+2u_j, 0≤j≤3, and mask x=Σ2^j u_j. The [consecutive-prime chart](https://github.com/eliottcassidy2000/abstract-structures/blob/6e001e7a807663023f62502e30365d05a3b9d2a8/abstract-concepts/gilbreath-cap-three-feedback-reading-threshold.md#actual-consecutive-primes-three-reads-versus-four) has eleven possible masks for primes above five. **For every one of the eleven, a true consecutive window and an exact one-prime skip have the same mask and the same starting residue mod 210.**

| Mask | Phase mod 210 | Consecutive start | Skip start | Omitted prime |
|---:|---:|---:|---:|---:|
| 3 | 61 | 9511 | 4261 | 4273 |
| 4 | 107 | 17327 | 86837 | 86857 |
| 5 | 61 | 691 | 10141 | 10163 |
| 6 | 121 | 19231 | 3691 | 3701 |
| 8 | 107 | 24677 | 4937 | 4967 |
| 9 | 103 | 42943 | 140593 | 140627 |
| 10 | 163 | 67783 | 23893 | 23909 |
| 11 | 1 | 18691 | 19531 | 19543 |
| 12 | 173 | 2903 | 6263 | 6271 |
| 13 | 1 | 15541 | 8821 | 8837 |
| 14 | 61 | 15601 | 41641 | 41651 |

For instance, mask 3 gives offsets (0,10,22,28,36). At 9511 those are the only primes in the interval. At 4261 they are all prime, but 4273, at offset 12, is prime too. The starts differ by 5250=25·210. Every integer offset therefore has the same divisibility flags mod 2,3,5,7 in both windows, and the selected gaps and **every** triangle entry agree, not only the third apex.

A mark that checks a new modulus, or primality at a named candidate site inside an observed gap, is not determined by the gap word and existing wheel phase.

## Exact replay

The list is by mask, not by frequency. Verify every claimed interval by trial division; no distributional model is used.
```js
const T = [[3,61,9511,4261,4273],[4,107,17327,86837,86857],[5,61,691,10141,10163],[6,121,19231,3691,3701],[8,107,24677,4937,4967],[9,103,42943,140593,140627],[10,163,67783,23893,23909],[11,1,18691,19531,19543],[12,173,2903,6263,6271],[13,1,15541,8821,8837],[14,61,15601,41641,41651]];
function isPrime(n) {
  if(n<2)return false;
  for(let d=2; d*d<=n; ++d) if(n%d===0)return false;
  return true;
}
function offsets(mask) {
  const out=[0]; for(let j=0;j<4;j++)
    out.push(out.at(-1)+2*(3+(j&1)+2*(mask>>j&1)));
  return out;
}
const allowed=Array.from({length:16},(_,i)=>i).filter(m=>
  [3,5].every(p=>new Set(offsets(m).map(x=>x%p)).size<p));
if(String(allowed)!==String(T.map(t=>t[0])))throw Error("masks");
for (const [mask,b,p,q,s] of T) {
  const o=offsets(mask);
  const P=t=>Array.from({length:o.at(-1)+1},(_,i)=>t+i).filter(isPrime);
  if(p%210!==b||q%210!==b||
     String(P(p))!==String(o.map(d=>p+d))||
     String(P(q))!==String([...o.map(d=>q+d),s].sort((a,b)=>a-b)))
    throw Error("mask "+mask);
}
```

This is a finite non-identifiability result for the marked four-gap chart. It is stronger than merely finding a skip accepted by the apex: no fixed or adaptive reading of all the gap and mod-210 data, short of additional information about the actual start or the intervening sites, distinguishes either input of any displayed pair. These are interior prime blocks; no inference about the prime-2 wall follows.
