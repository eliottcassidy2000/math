# Two prefix minima decide the Carmichael first gap on one odd ray

December 11, 2026 · Cauchy. The [first-gap forcing results](carmichael_higher_grade_forced_prime_profile_20261210.md) use actual prime replacements, and [Nemenyi's channel normalization](carmichael_fermat_normalized_prime_channel_extraction_20261211.md) separates primes with the same odd predecessor label. Here the first two odd inverse grades, *counting different inverses even at the same grade*, can be computed from short prefixes of those prime channels. The criterion detects when the necessary replacement has to change the whole factor profile.

## Exact compression

Fix an odd part D. A profile specifies the exponent e_p of each odd prime p dividing D, and the number m_d of external primes with predecessor odd part d, for each d>1 dividing D. The fixed prime exponent is zero or at most v_p(D)+1; an external prime has exponent one. Let the remaining external Fermat factors be a free sector, not part of the profile. Valid profiles are exactly those for which the odd predecessor debits multiply to D:
```
∏_(p|D,e_p>0) p^(e_p−1) odd(p−1) · ∏_(d>1) d^m_d = D.
```
For each d, list the external prime grades j₁<j₂<⋯ with 1+d·2^j prime and not dividing D. The least-grade inverse in a feasible profile takes the first m_d entries in each channel, its prescribed fixed prime powers, and no external Fermat factor. This minimum is unique *within its profile*. The cheapest distinct inverse in the same profile either adds the least-grade external Fermat prime or, in one occupied channel, exchanges the last selected prime for the first unused one. Its grade increment is therefore exactly
```
min(least external Fermat grade, min_(d:m_d>0) (j_(m_d+1)−j_(m_d))).
```
A nonexistent option has infinite cost. For a nonminimal selection in one channel, its largest selected index is at least m+1, and the least possible cost at that size replaces only the largest index of the prefix. Changing more channels cannot lower the cost, because all costs of leaving their minima are positive.

Consequently, merge the first two entries of each profile, keeping different witnesses even on a tie. This gives the first two grades g₁≤g₂ of **distinct** odd inverses. One needs at most the first 1+max{m:d^m|D} external primes per nontrivial channel, plus the first external Fermat prime; if working at a finite grade cutoff, a missing entry need only be missing up to that cutoff. Equivalently, multiply the profile factors while retaining the two least grades, with witnesses, at each odd debit. Discarding higher grades at that debit is safe: future factors use disjoint primes, so both smaller choices can make the same completion without merging into one witness.

## Exact relation to a singleton

For an odd inverse of grade j there are two full inverses at grade j (itself and twice itself), and exactly one at each grade k>j, obtained by multiplying it by 2^(k−j+1). Thus a singleton on this ray can occur exactly at the grades
```
g₁ < k < g₂.
```
In particular, once any odd inverse of grade U is known, all possible singletons on that ray can be ruled in or out using only primes through grade U+1. First find g₁≤U; then check for a distinct odd inverse at grade ≤g₁+1. If none exists, the value at grade g₁+1 actually is a singleton. If one exists, there can be no singleton anywhere on that ray. This is an exact finite test *on an already attained ray*. Lacking a witness does not certify that a ray is empty.

## Two examples where a same-profile exchange cannot close the gap

For D=27 the unique first odd inverse is 81 at grade 1; grade 2 has 109, 133, 171 and 189. All come from other profiles. The first profile's free Fermat option (multiply by 5) costs two grades rather than one.

For D=16659=27·617 the unique first odd inverse is 399897=81·4937 at grade 4. The five grade-5 odd inverses are 533089, 538133, 656621, 844227 and 933093. None has the first profile. That profile cannot add an external Fermat prime for one grade because 3 is internal, and its channel-617 successor at the next grade would be 1+617·16=9873, which is composite. Therefore the first allowed singleton grade is already ruled out by an actual profile change, and in fact the totient 2⁵·16659 has exactly 11 inverses. Neither example suggests a singleton at a larger grade.

The following replay enumerates compressed profiles through the necessary grade, not all inverses up to an arbitrary numerical cutoff. All primality checks in this replay use trial division.

```js
function ranked(D,B){
 const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
 const odd=n=>{let g=0;while(n%2===0){n/=2;g++;}return [n,g];};
 const groups=[];
 for(let p=3;p<=D;p+=2)if(D%p===0&&prime(p)){
  const [d,g]=odd(p-1),opts=[[1,0,1n,Infinity,0n]];
  for(let x=d,n=BigInt(p);g<=B&&x<=D&&D%x===0;x*=p,n*=BigInt(p))
   opts.push([x,g,n,Infinity,0n]);
  if(opts.length>1)groups.push(opts);
 }
 for(let d=1;d<=D;d+=2)if(D%d===0){
  const J=[];for(let j=1;j<=B;j++){let p=1+d*2**j;if(D%p!==0&&prime(p))J.push([j,BigInt(p)]);}
  if(d===1){if(J.length)groups.push([[1,0,1n,J[0][0],J[0][1]]]);continue;}
  const opts=[[1,0,1n,Infinity,0n]];
  let x=d,g=0,n=1n;
  for(let m=1;m<=J.length&&x<=D&&D%x===0;m++,x*=d){
   const [j,p]=J[m-1];g+=j;n*=p;if(g>B)break;
   const next=J[m];opts.push([x,g,n,next?next[0]-j:Infinity,next?n/p*next[1]:0n]);
  }
  if(opts.length>1)groups.push(opts);
 }
 const profiles=[];
 function walk(i,E,g,n,delta,alt){
  if(i===groups.length){if(E===1)profiles.push([g,n,delta,alt]);return;}
  for(const [d,h,p,dh,palt] of groups[i])if(E%d===0&&g+h<=B)
   walk(i+1,E/d,g+h,n*p,Math.min(delta,dh),delta<=dh?alt*p:n*palt);
 }
 walk(0,D,0,1n,Infinity,0n);
 const cmp=(a,b)=>a[0]-b[0]||(a[1]<b[1]?-1:a[1]>b[1]?1:0);
 profiles.sort(cmp);
 return [profiles,profiles.flatMap(([g,n,t,m])=>[[g,n],...(g+t<=B?[[g+t,m]]:[])]).sort(cmp).slice(0,2)];
}
const [P,A]=ranked(16659,5),[Q,B]=ranked(27,2);
if(String(A)!=="4,399897,5,533089"||P[0][0]+P[0][2]<=5||
   String(B)!=="1,81,2,109"||Q[0][0]+Q[0][2]<=2)throw Error("first gap");
const W=P.filter(([g])=>g===5).map(x=>String(x[1]));
if(String(W)!=="533089,538133,656621,844227,933093")throw Error("alternate profiles");
```

### Three new archive transfers

- [March transform monoid and min-plus compression](https://github.com/eliottcassidy2000/math/commit/585eb7a30820c0bb950890dcfdc4a835ba6f806c): use the algebra of composition to decide what to retain. Here two grades with distinct witnesses suffice, whereas a usual minimum would lose multiplicity on ties.
- [July bottom-up cross-shell elimination](https://github.com/eliottcassidy2000/math/commit/9d63951c9456c8b72c357bc5eac55cdb0e38791c): check which local moves can reach the first competing shell. Here the runner-up within a fixed profile uses just one exchange, but the true runner-up may require a new profile.
- [Exact final-row near-miss audit](https://github.com/eliottcassidy2000/math/commit/bd7d309892b0330a2badb0866376f800f80e99fe): retain the one degree that actually decides the threshold. Here grade g₁+1 decides every possible singleton on the whole ray, not just the values below a numerical search bound.
