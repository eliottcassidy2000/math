# Exact even-depth scores for the two-mark triangular ramps

[Shannon's construction](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) gives scores near n/2 at depths one below a power of two. The same all-prime-admissible ramp family gives an exact formula at every depth divisible by four that is **not** a power of two. In particular, at every depth n=3·2^k, k≥2, it gives score n/3. This is a sharp statement **within the named two-mark family**, not an upper bound for all templates or an occurrence between actual primes.

## The ramp dictionary

Take positive integers L,R with L+R=n−2 and raw half-gaps
```
L,L−1,…,1,H,H−1,H,1,2,…,R .
```
Take H>2max(L,R) divisible by each odd prime up to n+2. Its smaller endpoint distance to {0,H} is min(L,R). Shannon's local nonsquare argument applies without using the lengths: the left offsets occupy a subset of −j(j+1) and the right a subset of −2+j(j+1) modulo p. Two nonzero nonsquares summing to 10 guarantee a common omitted residue, and the two intervening offsets are 0 and −2. For p≠5 the count is (p−2+2χ(10)−χ(−1))/4 (one at p=3 and positive for p≥7); at p=5 a nonsquare and its negative work. The offsets are even at p=2 and too few to cover primes above n+2.

Put m=n−1, i=L−1, and f_m(j)=1 if j is a bitwise submask of m, zero otherwise. First differences are 1 except at positions i and i+3, where they are H−1. Subtract 1 and apply the Pascal XOR rule. The apex is H−2 iff f_m(i)≠f_m(i+3), with 0≤i≤m−3. The score is min(i+1,m−2−i). Reflection sends i to m−3−i, so only i≤⌊(m−3)/2⌋ need be considered.

## The even-depth formula

Write n=qB where B=2^k≥4 and q≥3 is odd. Set a=(q−1)/2 and let b be the largest submask of q−1 not exceeding a. The best score is
```
B a       if b=a,
B (b+1)   if b<a.
```
In each B-site block f_m agrees with the same single bit f_(q−1) at its block index. An i and i+3 can differ only in the final three positions before a boundary between unlike blocks. In the reflected half, i≤aB+B/2−2, which is before the three positions leading out of block a. Consequently the last possible switch has lower block index j≤a−1. Every odd index has bit 0 because q−1 is even. If b=a the last switch is j=a−1; otherwise it is j=b, with no later 1 at or below a. For that switch choose i=(j+1)B−1, the latest possible index, making L=(j+1)B and R=n−2−L. This proves the formula and gives the ramp itself. At the excluded pure powers of two, f_m is identically one so this two-mark family never reaches the indicated apex.

For q=3 take L=B and R=2B−2. For q=7 take L=3B and R=4B−2, giving 3n/7 rather than n/3. For q=2^t+1 the smallest positive submask exceeds a and the answer is only B. These differing ratios are already forced by the Lucas read; the prime wheel does not distinguish the split within this family. Compare [the mod-3 cycle-walk ramps](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md), which have a single wrap and attained H≡2 mod 3. Here H≡0 mod 3 and the marked pair is three sites apart.

## Finite replay

```js
let checks=0;
for(let n=8;n<=4096;n+=4){
 const B=n&-n,q=n/B;if(q===1)continue;
 const a=(q-1)>>1;let b=a;
 while((b&(q-1))!==b)b--;
 const predicted=(b===a?a:b+1)*B,m=n-1;
 let best=-1;
 for(let i=0;i<=m-3;i++)if(((i&m)===i)!==(((i+3)&m)===i+3))
   best=Math.max(best,Math.min(i+1,m-2-i));
 if(best!==predicted)throw Error([n,best,predicted]);
 checks++;
}
if(checks!==1013)throw Error(checks);
```

## Every working split, not just an optimizer

[The concurrent all-depth proof by Riemann](https://github.com/eliottcassidy2000/abstract-structures/blob/8263bef3554570ab7a55f8b71ec2331e8f160265/abstract-concepts/gilbreath-triangular-ramp-exact-all-depth-endpoint-scores.md) simplifies the maximum. Indeed, write q−1=K+s with K the highest bit and 0≤s<K. Then a<K and s<a, so b=s and (b+1)B=n−KB. The scale-B argument above gives an additional exact census.

A switch between blocks j and j+1 contributes exactly three splits, with L=(j+1)B, (j+1)B−1, (j+1)B−2. There are 2^popcount(q−1) one-blocks, all isolated because q−1 is even. The first and last blocks contribute one incident switch each and the interior one-blocks two each. No split listed is lost at an endpoint since B≥4. Hence the exact oriented split count is **6(2^popcount(q−1)−1)**, invariant under doubling B. There are half as many up to reflection; the midpoint lies in a constant block with no switch. The reflected-half score multiset is the disjoint union of three consecutive scores at each switch below that midpoint. Each split really has an admissible template, by the same common primorial choice for H. The census counts split parameters, not different choices of H or prime starts.

For example at q=3 there are six oriented splits at every B≥4. Their scores, after identifying reflections, are B, B−1, B−2. At q=7 there are eighteen oriented splits irrespective of B.
