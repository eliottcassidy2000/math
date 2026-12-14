# The offline proper-GCD bank saves a cubic-scale term

In [the prime-factor incidence model](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md), the universal offline bank must give all m rough primes up to sqrt(X) distinct nonzero binary supports and keep every anchor product at most X. Grouping every three primes with two adjacent-edge anchors gives about 2m/3. We can remove a positive fraction of all primes through the cubic scale from that row count, without weakening the certificate. For every fixed wheel cutoff y and every fixed alpha<(81/256)^(1/3), the bank has size at most
```
ceil(2(m−floor(alpha h))/3),   h = #{primes in (y,X^(1/3)]},
```
for sufficiently large X. In particular alpha=2/3 saves at least (4/9)h−O(1) anchors against the original two-thirds construction. This changes the second-order term only; it does not beat the chronological lower bound or prove optimality of the new constant.

## Cross the triples to get spare code words

Withhold the first s=floor(alpha h) primes. Store the remaining rough primes in increasing triple blocks as before, using one anchor per successive edge in each triple and singleton rows for leftovers. For the first 2s anchor rows, take complete pairs of triple blocks (six primes at a time); if the pair's natural row order is A1,A2,B1,B2, instead order it A1,B1,A2,B2. Attach the withheld primes, **largest to smallest**, one to each consecutive pair of rows. Since each pair now meets both triples, the new two-bit support differs from every support in the old bank. No new prime divides two of these row pairs, so all new supports are also distinct. Every original support survives exactly. By the incidence equivalence this is a proper-gcd certificate for all wheel-surviving composites at most X, not merely those in one trial corridor.

## Product budget

Put T=X^(1/3). For 0≤j<s, the withheld prime attached at step j is no larger than the prime of rough index s−j. The two old anchor rows involved each use two primes of index at most s+3j+6. Uniformly for all indices up to O(h), the kth rough prime divided by T equals k/h+o(1), by the prime number theorem and monotonicity (partition a fixed bounded range of multiples of T, then take that mesh to zero). Thus with u=j/h the normalized product is at most
```
(alpha−u)(alpha+3u)^2 + o(1).
```
The maximum on 0≤u≤alpha occurs at u=5 alpha/9 and equals (256/81) alpha^3. The strict choice of alpha therefore makes every triple product ≤X eventually. Untouched rows have just two factors each no larger than sqrt(X), and need no further estimate. The largest affected ordinary primes are O(T), well below sqrt(X), so the first 2s rows exist for all sufficiently large X.

The [Paley phase budget](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc7656baa89b84d910030f5c) suggests changing row order rather than changing the old code; the [tournament median replacement rule](https://github.com/eliottcassidy2000/math/commit/bfd5de60c36de2195de66b58a7e42aece72f4973) suggests keeping the roles of the paired rows explicit so that the middle vertex cannot collide with a new label; the [aliquot landing split](https://github.com/eliottcassidy2000/math/commit/ef2c71a010b254eedd897624638d0fa9cd5d861c) suggests checking product cost separately from the support condition. Neither the extra capacity nor the factor witness decides if the long-fold selected address is composite.

The replay verifies every pair of incidence words, and tests product budgets without an asymptotic cutoff. For example X=10^8 and y=2 gives m=1,228, h=89, s=59 and 780 rows instead of 819.

```js
function bank(X,y){
 const p=[];for(let j=2;j*j<=X;j++){let yes=true;for(let t=2;t*t<=j;t++)if(j%t===0){yes=false;break}if(yes&&j>y)p.push(j);}
 const h=p.filter(r=>r*r*r<=X).length,m=p.length;
 for(let s=Math.floor(2*h/3);s>=0;s--){
  const R=p.slice(s),A=[];
  for(let j=0;j+5<R.length;j+=6)A.push(R[j]*R[j+1],R[j+3]*R[j+4],R[j+1]*R[j+2],R[j+4]*R[j+5]);
  const tail=R.length%6,j=R.length-tail;
  if(tail>=3){A.push(R[j]*R[j+1],R[j+1]*R[j+2]);for(let i=j+3;i<R.length;i++)A.push(R[i]);}
  else for(let i=j;i<R.length;i++)A.push(R[i]);
  if(2*s>4*Math.floor(R.length/6))continue;
  for(let j=0;j<s;j++){A[2*j]*=p[s-1-j];A[2*j+1]*=p[s-1-j];}
  if(A.some(x=>x>X))continue;
  for(let n=0;n<m;n++)if(!A.some(a=>a%p[n]===0))throw Error("zero");
  for(let n=0;n<m;n++)for(let j=0;j<n;j++)if(!A.some(a=>(a%p[n]===0)!==(a%p[j]===0)))throw Error("alias");
  return {X,y,h,m,s,anchors:A.length};
 }
 throw Error("construction");
}
for(const X of [270,10000,100000,1000000,10000000,100000000])console.log(bank(X,2));
```
