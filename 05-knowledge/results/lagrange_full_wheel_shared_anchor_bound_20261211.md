# Two shared anchor masks raise the full eleven-mark wheel cutoff to 2357

2026-12-11 · Lagrange. Extends [Kaczynski's star bound](kaczynski_full_eleven_prime_wheel_finite_totative_capacity_certificate_20261211.md). The [three-layer overlap note](kaczynski_sparse_miss_history_multiscale_functional_law_20261211.md) and [Frankl two-witness discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797024245249859) suggest retaining the same mask when taking a bound across two witnesses, rather than combining separately optimized overlaps.

For the full wheel at d=9240 the finite bracket improves to **2357 ≤ B_full(d) ≤ 16487**. The upper bound is the previous explicit chart; this note changes only the lower bound.

Set X=92400, R=2310. The mandatory-prime chart leaves the same 19,190 gaps for every admissible phase β: the offsets in [0,X) with gcd(h−β,R)=1, less the ten marks. For an active prime p let C_p be the members of this baseline covered by its chosen residue. Each C_p avoids the marks. Define T⁺(L), T⁻(L) to be the maximum and minimum counts of R-wheel totatives in a length-L cyclic window, including repetitions.

Count coverage by the smallest covering prime. On the progression for p≥19, the offset index z runs over an initial interval of length at most L=ceil(X/p). Since p is a unit mod R, baseline membership is gcd(z+u,R)=1 for one phase u. The residues removed by 13 and 17 become z≡a (mod 13) and z≡b (mod 17). Therefore an upper bound on the number newly covered by p is
     
    J(L) = max_{u mod R, a mod 13, b mod 17}
        #{0≤z<L: gcd(z+u,R)=1, z≠a mod 13, z≠b mod 17}.
     
Extending a shorter progression to length L cannot lower this count. The same u supplies all joint counts N−A_a−B_b+I_ab inside the maximization. Relaxing the mark exclusions when maximizing keeps the bound valid.

We can further subtract disjoint guaranteed losses from primes q in the first ten active primes, 19≤q<p. In the p-progression count the offsets whose *earliest* covering prime before p is q. The baseline intersection C_p∩C_q has at least T⁻(floor(X/(pq))) points, while its intersections with C_s for s<q have at most T⁺(ceil(X/(pqs))) each. Thus its contribution to those losses is at least
     
    max(0, T⁻(floor(X/(pq))) − sum_{s<q} T⁺(ceil(X/(pqs)))).

These losses are disjoint from one another and from the two anchors already removed by J. For p=13 use T⁺(ceil(X/13)); for p=17 use the original star increment. One may assume every available prime is assigned some allowed class: every active prime exceeds the number of marks and adding a class cannot hurt.

| cutoff | cumulative upper bound on coverage |
|---:|---:|
| 1669 | 18121 |
| 2141 | 18891 |
| 2351 | 19181 |
| 2357 | 19192 |

There is no prime between 2351 and 2357; at 2351 we are nine gaps short even in the relaxation. Passing the bound at 2357 does not construct a chart. This calculation concerns covering all gaps, not primality of the marks or the protected core.

## Exact replay (JavaScript)

```js

const D=92400,R=2310,W=19190;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const tot=Array.from({length:R},(_,i)=>+(gcd(i,R)===1)), two=[...tot,...tot], pref=[0];
for(const x of two)pref.push(pref.at(-1)+x);
const ext=new Map();
function B(n){if(!ext.has(n)){let a=Infinity,b=0;for(let j=0;j<R;j++){const k=pref[j+n%R]-pref[j]+480*Math.floor(n/R);a=Math.min(a,k);b=Math.max(b,k);}ext.set(n,[a,b]);}return ext.get(n);}
const P=[];for(let p=13;p<10000;p++)if(!P.some(q=>q*q<=p&&p%q===0)&&[2,3,5,7,11].every(q=>p%q))P.push(p);
function joint(L,q,s){ // max exact on an L-term progression after avoiding residues of q and s
 const a=new Int16Array(q),b=new Int16Array(s),ab=new Int16Array(q*s);
 let best=-1, minBest=Infinity;
 for(let h=0;h<R;h++){
  a.fill(0);b.fill(0);ab.fill(0);
  let N=0, x=0,y=0,u=h;
  for(let z=0;z<L;z++){if(tot[u]){N++;a[x]++;b[y]++;ab[x*s+y]++;} if(++x===q)x=0;if(++y===s)y=0;if(++u===R)u=0;}
  let loss=Infinity;
  for(let i=0;i<q;i++)for(let j=0;j<s;j++)loss=Math.min(loss,a[i]+b[j]-ab[i*s+j]);
  best=Math.max(best,N-loss);minBest=Math.min(minBest,loss);
 }
 return best;
}
let total=0, base=0, ledger=[], anchor=[13,17];
for(let i=0;i<P.length;i++){
 let p=P[i],L=Math.ceil(D/p), raw=B(L)[1];
 if(i===1)raw-=B(Math.floor(D/(13*p)))[0];
 if(i>=2)raw=joint(L,...anchor);
 base+=raw;
 let more=0;
 for(let a=2;a<Math.min(i,10);a++){
  const q=P[a]; let v=B(Math.floor(D/(p*q)))[0];
  for(let j=0;j<a;j++)v-=B(Math.ceil(D/(p*q*P[j])))[1];
  more+=Math.max(0,v);
 }
 total+=raw-more;
 ledger.push([p,total,base,raw,more]);
 if(total>=W)break;
}
const expected = new Map([[1669,18121],[2141,18891],[2351,19181],[2357,19192]]);
for (const [p, cap] of ledger) if (expected.has(p) && expected.get(p)!==cap) throw Error(p);
if (ledger.at(-1)[0] !== 2357) throw Error("cutoff");
```
