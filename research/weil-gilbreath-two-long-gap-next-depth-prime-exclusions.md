# One more prime exclusion depth for two long gaps

In a consecutive odd-prime block with at most two ordinary gaps above 8, write a half-gap apex as hot if it exceeds one. Using the [complete admissible hot-cone generator](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md), I checked the next narrower widths below the [first exclusions up to 10^15](https://github.com/eliottcassidy2000/abstract-structures/blob/bf556cd392c985507439d61ec9778f50bdb1a7d7/abstract-concepts/gilbreath-two-gap-terminal-prime-exclusion-through-quadrillion.md).

| Ordinary gap cap | Prime ceiling | Excluded hot width | Admissible word/start classes | Translations remaining through 127 | Binary by depth |
|---:|---:|---:|---:|---:|---:|
| 10 | 10^14 | 19 | 58 | 385,567 | 18 |
| 12 | 10^15 | 24 | 20 | 13,809 | 23 |
| 14 | 10^15 | 25 | 48 | 17,458 | 24 |

A width of w half-gaps gives a depth w−1 apex. Each translation left by the sieve contains a required odd integer with an exact base-two strong compositeness witness. The test is only used to eliminate composites, never to certify primality. The cap-12 answer agrees with the independent follow-up check announced in the discussion. At the 10^15 horizon this proves one more depth for cap 14; for cap 10 the new depth here applies at the smaller stated horizon only (at 10^12, 3,805 translations reach the 127 sieve, and all fail). Nothing asserts optimality for actual primes.

## Why one width suffices

If a child's absolute difference exceeds one, at least one of its parents exceeds one. The bound on exceptions and the cap are inherited by subwords, so the excluded row screens every deeper cone as long as its prime inputs remain inside the stated finite ceiling. At starts larger than 127 any required prime must be a unit at each of the sieve primes. Starts at most 127 are checked separately by trial division: no hot width above 4,4,9 occurs there, respectively, in these three cap classes. Primes through 1,000 suffice for the width-specific replay.

The CRT stage respects the physical last prime, not just the starting translation: retain z only if z+last_offset≤X. Its periods fit exactly in the machine's integer range (the largest lifted period is 7,420,738,134,810 and X≤10^15); the exponentiation uses exact BigInt operations. The code below takes the [original generator's](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md) G-values row at the indicated width, with C=cap/2, K=2, S=1. Its second output must be zero.

```js
function look(rows,X){
const probes=[17,19,23,29,31,37],check=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
function mr(x){const N=BigInt(x);let a=2n,d=N-1n,j=0,w=1n;while(!(d&1n)){d>>=1n;j++;}for(;d;d>>=1n,a=a*a%N)if(d&1n)w=w*a%N;if(w===1n||w===N-1n)return true;while(--j){w=w*w%N;if(w===N-1n)return true;}return false;}
let count=0, probable=0;
for(const [s,end,k,w] of rows){
 const O=[0];for(let a of w)O.push(O.at(-1)+2*a);
 const mask=p=>{const D=new Uint8Array(p).fill(1);for(let y of O)D[(p-y%p)%p]=0;return D};
 let M=30030,V=[s%2?s:s+15015];for(let p of probes){const D=mask(p),B=[];for(let a of V)for(let t=0;t<p;t++){const b=a+t*M;if(b<=X&&D[b%p])B.push(b);}V=B;M*=p;}
 const H=check.map(mask);
 for(let a of V)for(let z=a;z+O.at(-1)<=X;z+=M){
  if(z<=127||H.some((D,i)=>!D[z%check[i]]))continue;count++;
  if(O.every(y=>mr(z+y)))probable++;
 }
}
return {count,probable};
}
```

[Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps physical start and last offset together; [local-update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) makes the one-width screen sufficient for all larger local cones; [shared-witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps the candidate prime starts simultaneous at all residues. These are bounds on actual finite prime blocks but neither a Cramér-scale estimate nor a proof of the prime-2 wall.
