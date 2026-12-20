# In the cap-nine decoder, the 18 count is already in the span

Extend the [14-reset decoder](https://github.com/eliottcassidy2000/math/blob/967f692c0aabfaab5e1620825c74d2c4869bf0ba/research/weil-gilbreath-cap-seven-14-mark-synchronized-gap-decoder.md). Gaps are in {2,6,10,14,18}, all vertices avoid 0 mod 3, and the endpoint residues r0,rL are represented by 1 or 2. Read B=1[g=6 or 14] and H=1[g=14], as well as the initial mod-3 phase and the total span S. This determines the final residue too. If J is the number of 14s and K the number of 18s, then

    S = 6L + 12(J+K) + 4(rL−r0).

For each step, gap = 6 + 12·1[g∈{14,18}] + 4(r_next−r_previous). Indeed 2 moves from 2 to 1, 10 moves from 1 to 2, 6 holds, 14 moves from 2 to 1, and 18 holds. Sum the identity. Hence the side read "how many 18s?" costs nothing with the stated receipt, even though the positions may matter.

## Exact mod-3 ambiguity

Between successive fixed 14s (and at the two ends), the starting and ending states of each interval are known: a 14 has input 2 and output 1. Let u_i be the number of unmarked slots with B=0 in interval i, and let e_i=0 when its endpoints match and 1 otherwise. Such slots can be flips (2 or 10) or holds (18), while the other non-reset slots are 6. The flips must alternate, determined by their first state. If v_i slots are occupied by 18s, the only condition for the interval is u_i−v_i ≡ e_i mod 2. The number of completions of the receipt in the mod-3 model is therefore

    [z^K] ∏_i Σ_{0≤v≤u_i, v≡u_i−e_i (mod 2)} binom(u_i,v) z^v.

The model is exact for mod 3: every subset satisfying this rule produces one word, whose span automatically agrees by the telescoping identity. Primality and other wheel primes can further thin the fibers. This refines the [cap-nine integer collision](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md) and is the same distinction as in the [14-support quotient](https://github.com/eliottcassidy2000/math/blob/45892f41fc96120feed0363fa79c0705a8672bcf/research/nemenyi-gilbreath-68-gap-fourteen-support-quotient.md): knowing the number of marks is not the same as knowing their locations.

## Actual depth-six collision

Both prime blocks start at 19 mod 30, have L=7 and S=54, have no 6 or 14, and contain one 18. Thus the reduced parity tape, 14-support, and count of 18s all agree. Yet

    2144449: 10 18 2 10 2 10 2 -> depth 6 equals 8
    2158549: 18 10 2 10 2 10 2 -> depth 6 equals 0.

The two words just exchange the first two gaps. There are seven mod-3 completions of the shared receipt, one for each possible 18 position. Both displayed words have exact prime adjacency:

```js
function prime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true}
for(const [s,g,v] of [[2144449,[10,18,2,10,2,10,2],8],[2158549,[18,10,2,10,2,10,2],0]]){
 let p=s;
 if(!prime(p))throw Error("start");
 for(const x of g){
  for(let i=1;i<x;i++)if(prime(p+i))throw Error("skipped prime");
  p+=x;if(!prime(p))throw Error("mark");
 }
 let b=g.slice();
 while(b.length>1)b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 if(b[0]!==v)throw Error("depth six");
}
```
