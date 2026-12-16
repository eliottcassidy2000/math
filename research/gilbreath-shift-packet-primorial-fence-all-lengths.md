# The primorial fence for long Gilbreath shift packets

The [three certified shift-15 packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) attain ten endpoints. The [shift-30 calculation](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md) gives the first locally admissible shift for eleven. Here is the all-length extension, restricted to this same prescribed offset family.

Write $E_j$a$=c_j+2ja$, where $c_0,…,c_5=0,0,4,18,34,34$ and $c_j=70$ for $j\ge6$. Take $L\ge10$ endpoint marks, $0\le j<L$, and set $P_L=\prod_{3\le p\le L-6}p$, over primes. Call a positive shift admissible if the offsets do not fill the residues at any prime.

**Theorem.** Every admissible shift is divisible by $P_L$. For $L\ge20$, one of $P_L,2P_L,\ldots,13P_L$ is admissible. Exactly which multiples work is decided by the primes in $(L-6,L]$; there are at most two there for $L\ge20$. At each of those primes at most six shift residues fail. Thus if $r_p$ counts failed residues at such a prime, the exact density among positive shifts is
\[
P_L^{-1}\prod_{L-6<p\le L}\left$1-\frac{r_p}{p}\right$.
\]

**Proof.** The tail has $L-6$ terms in an arithmetic progression of step $2a$. An odd prime $p\le L-6$ not dividing $a$ sees a complete period. If $p\mid a$, the entire pattern reduces to at most the five values $0,4,18,34,70$. For $p=3,5$ these occupy two and three residues respectively; for $p\ge7$ there are at most five. The parity test always passes and $p>L$ cannot be covered by $L$ marks.

For a boundary prime and $a\not\equiv0\pmod p$, the tail misses the residue $E_L$a$$: its tail indices differ from $L$ by integers from 1 to $L-6<p$. Any failure therefore forces one of the six equations
\[
2$L-j$a\equiv c_j-70\pmod p,\qquad 0\le j\le5.
\]
For $L\ge20$ the boundary primes exceed thirteen, so none divides any of $70,66,52,36$. Each equation then has at most one solution, even if its left coefficient vanishes. The six-integer interval contains at most two primes: if all three odd integers were prime, the one divisible by three would have to be three. The thirteen multipliers are distinct modulo each boundary prime, and multiplication by $P_L$ is invertible there. At most twelve of the thirteen are excluded. The density formula follows by CRT.

Equivalently, if $q$ is the least odd prime not dividing a fixed shift $a$, there are at most $q+5$ locally admissible endpoints at that shift. This is a **tail-period obstruction**, regardless of whether the early marks force an earlier stop. It also forbids a prime realization with starting prime greater than $q$ once $L\ge q+6$.

Exact finite minima: $L=10,11,12,13,14,15,16,17,18,19,20,21,22$ give $15,30,30,105,105,105,210,1155,1155,15015,15015,30030,30030$. Through $L=300$, the only multipliers above one occur at $L=10$ $multiplier five$ and $L=11,12,16,21,22,42,58,88,142$ $multiplier two$. The point of the uniform bound is not that two is always enough; the replay makes no such inference.

```js
const p = Array.from({length:299},(_,i)=>i+2).filter(n=>{
  for(let d=2;d*d<=n;d++) if(n%d===0) return false;
  return n>2;
});
const c=[0,0,4,18,34,34], exceptions=[];
for(let L=10;L<=300;L++){
  const P=p.filter(q=>q<=L-6).reduce((a,q)=>a*BigInt(q),1n);
  const B=p.filter(q=>q>L-6&&q<=L);
  let k=1;
  while(B.some(q=>{
    const a=Number((P*BigInt(k))%BigInt(q));
    return new Set(Array.from({length:L},(_,j)=>((c[j]??70)+2*j*a)%q)).size===q;
  })) k++;
  if(L>=20&&k>13) throw Error(L);
  if(k>1) exceptions.push([L,k]);
  if(L<=22) console.log(L,String(P*BigInt(k)));
}
console.log(exceptions);
```

The distinction from the partial-wheel search is useful: this primorial divides the **shift**, whereas the search wheel constrains the **starting prime**. Enlarging the starting-prime wheel cannot fix a forbidden shift. Passing the fence does not make the endpoint primes, or rule out extra primes between them. No unbounded consecutive-prime realization or Gilbreath proof follows.

## Sharp factor two (refinement)

**For every endpoint count L ≥ 11, the least admissible shift is either P_L or 2P_L.** The factor two is necessary, for example at L=142. This sharpens the factor thirteen also obtained in the [parallel exact fringe analysis](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md).

For a boundary prime p > 247, write h=p−(L−6). The h missing residues of the tail are precisely E_k(a) with indices k≡6−h,…,5 modulo p, using the tail formula 70+2ka at those indices. For each such k, the possible slopes that let an early endpoint cover it are the rational set
`A_k = {(c_j−70)/(2(k−j)) : 0≤j≤5, j≠k}`
reduced modulo p. The early endpoint with j=k cannot cover it because c_j−70 is nonzero modulo p. Hence the forbidden slopes are the intersection of the reductions of A_(6−h),…,A_5. Over the rationals the intersection is:

| h | forbidden slopes |
| --: | :-- |
| 1 | −7, −35/4, −11, −13, −18 |
| 2 | −35/4 |
| 3–6 | none |

This intersection commutes with reduction at p > 247: after reducing individual fractions, the maximum absolute cross determinant between a fraction in A_(6−h) and any in A_(6−h),…,A_5 is 247 (or use the coarser bound 280 below). Thus distinct fractions cannot coincide. The largest absolute cross determinant comparing twice a slope of the h=1 set with a slope of that set is 140. No rational equality occurs. The h=2 singleton also contains no doubling pair modulo p > 247.

Only p=L−5 or L−4 can now obstruct, and at most one of these two consecutive integers is an odd prime. If P_L is forbidden there, 2P_L is not. For L≥286 the entire odd-prime fringe lies above even the coarser cutoff 280. The finite replay above through 300 handles all smaller L≥11.

A [parallel refinement through 1,000 marks](https://github.com/eliottcassidy2000/math/blob/290481a678bba6622e05055c747b7cb20fe7ccd0/research/gilbreath-constant-tail-all-length-primorial-shift-law.md) gives the same eventual dichotomy with a tighter direct prime cutoff. The finite replay here incorporates the small lengths, including the isolated L=10 multiplier five.

To check the determinant cutoff without using the sharp maximum, all reduced numerators in the six sets have absolute value ≤35, and denominators ≤5. Direct cross-multiplication of the five entries in each of the six sets gives the displayed maximum 247; the 280 cutoff follows also by noting the only denominator five is 18/5, so a same-sign comparison is at most 175, a mixed-sign comparison not involving 18/5 is at most 280, and the comparison involving 18/5 is at most 175+72=247. None of this provides a prime realization.
