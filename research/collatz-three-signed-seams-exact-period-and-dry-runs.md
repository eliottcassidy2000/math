# Three signed Collatz seams: least period and exact gap census

On the fixed shared-seed pair with two length-32 first joins, consider the simultaneous table seams modulo 47, 727, and 8975, with a common window index and with a chosen sign for each modulus. The [first-window proof](https://github.com/eliottcassidy2000/math/blob/0478f49e3717bf8e0f32c48fd3c34daee9e1a259/research/heraclitus_collatz_same_start_all_three_signed_seams_exact_rungs.md) identifies the first eligible index of each sign. Here we count all eligible indices and the maximum wait in each schedule. Eligibility describes whether some seed on any exact rung long enough realizes the index. It does not allow changing the seed between the three seams.

Every sign schedule has least period **1,992,628**, a factor five smaller than the product of the four raw window periods. Counts below are per least period. A dry run is the number of successive ineligible indices strictly between eligible ones.

| Signs at 47, 727, 8975 | Eligible windows | Longest dry run | Eligible index preceding that run |
| --- | ---: | ---: | ---: |
| +++ | 5060 | 3927 | 351820 |
| ++− | 5175 | 5219 | 80227 |
| +−+ | 4400 | 3334 | 1669389 |
| +−− | 4500 | 3871 | 1976462 |
| −++ | 7084 | 2544 | 1413972 |
| −+− | 7245 | 2422 | 1640675 |
| −−+ | 6160 | 2414 | 1715349 |
| −−− | 6300 | 2327 | 331587 |

A single index can offer multiple signs only across different exponent phases. In one least period, 34,710 indices offer exactly one sign triple, 5,251 offer two, and 178 offer four; all others offer none. **A fixed seed admits at most one sign triple**, and its windows, if any, are one residue class modulo the full period **9,963,140**, clipped to the finite ascent. The factor of five disappears only when allowing the seed to vary.

## Why these are exact

The local read in the shifted height is `Z_i=(9B/64)(9/8)^i = 39s/64 mod q` for `q=47,727,25,359`. The signs at 25 and 359 must agree. For fixed seed, a sign at odd-order clocks 47, 727, and 359 uniquely determines a local index modulo its clock period; both signs cannot occur at any one of these clocks, since the two nonzero targets differ by multiplication by −1, not in an odd-order subgroup. The target at 25 is a unit and has at most one index for the sign already forced by 359. The periods 23, 121, 20, 179 are pairwise coprime. Thus any fixed seed that passes all four reads has precisely one joint window class modulo their product, before clipping.

For existence over seeds, use the two possible low exponent residues 0 or 5 modulo 8 supplied on each exact rung at least seven. The four exponent periods are 23, 728, 20, 179. The only common divisor between two of these periods is 4 between 728 and 20. Keeping the same branch resolves it. The existing integrality class for the fixed pair can be imposed by parity as in the first-window proof. For each branch and sign, take the Cartesian product of the four nonempty-window lists and combine the window residues by CRT. Necessity and sufficiency hold at every index on a rung with `k >= max(7,i+4)`. The two branches give disjoint window sets for each sign in this example, which the replay checks rather than assumes.

The product of local window periods is a period before projection. To find the least period of each projected schedule it suffices to try dividing this product by its prime factors, retaining a divisor only when shifting the entire marked set by it preserves the set. Consecutive sorted hits (with cyclic wrap) give the exact longest dry run. These calculations are about overlap of modular table pages, not a third join or a descent proof.

## Replay

The local Pell update and CRT model are from the first-window proof cited above. In the replay the counts are printed over the full period; divide them by five for the displayed least-period counts. Longest gaps do not change.

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
const m=(a,p)=>(a%p+p)%p;
function inv(a,n){
 let b=n,u=1n,v=0n;a=m(a,n);
 while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}
 if(a!==1n)throw Error('not invertible');return m(u,n);
}
function gcd(a,b){return b?gcd(b,a%b):a;}
function crt([a,n],[b,p]){
 const g=gcd(n,p);if((b-a)%g)throw Error('incompatible');
 const t=p/g===1n?0n:m((b-a)/g*inv(n/g,p/g),p/g);
 return [m(a+n*t,n*(p/g)),n*(p/g)];
}

const spec=[[47n,23,23],[727n,728,121],[25n,20,20],[359n,179,179]];
function table([p,E,W]){
 const f=inv(64n,p),G=9n*inv(8n,p)%p,c=39n*f%p,ip=inv(P,p);
 const rows=Array.from({length:W},()=>[[],[]]);let u=1n,v=1n,z=1n;
 for(let i=0;i<W;i++){if(i&&z===1n)throw Error('short window period');z=z*G%p;}
 if(z!==1n)throw Error('bad window period');
 for(let e=0;e<E;e++){
  if(e&&u===1n&&v===1n)throw Error('short clock period');
  const B=m((8n*J*v*v+K)*ip,p);let z=m(9n*f*B,p);
  for(let i=0;i<W;i++,z=z*G%p){if(z===c)rows[i][0].push(e);if(z===m(-c,p))rows[i][1].push(e);}
  [u,v]=[(5n*u+12n*v)%p,(2n*u+5n*v)%p];
 }
 if(u!==1n||v!==1n)throw Error('bad clock period');return rows;
}
const rows=spec.map(table);

const all=new Map, stats=[];
for(let s=0;s<8;s++){
 const signs=[s>>2,s>>1&1,s&1,s&1],bank=new Map;
 for(const c of [0,5]){
  const opt=rows.map((r,j)=>r.flatMap((q,i)=>q[signs[j]].some(e=>j===1?e%8===c:j===2?e%4===c%4:true)?[i]:[]));
  let start=[[0n,1n]];for(let j=0;j<4;j++)start=start.flatMap(a=>opt[j].map(i=>crt(a,[BigInt(i),BigInt(spec[j][2])])));
  for(const [i,p] of start){let n=Number(i);if(bank.has(n))throw Error("overlap branches");bank.set(n,c);all.set(n,(all.get(n)||0)|(1<<s));}
 }
 const period=Number(spec.reduce((a,x)=>a*BigInt(x[2]),1n));const a=[...bank.keys()].sort((a,b)=>a-b);
 let pp=period;for(const p of [2,5,11,23,179])while(pp%p===0&&a.every(i=>bank.has((i+pp/p)%period)))pp/=p;
 let max=0,site;
 for(let j=0;j<a.length;j++){let b=a[j+1]??a[0]+period;if(b-a[j]>max){max=b-a[j];site=a[j];}}
 stats.push([s,a.length,max-1,site,pp]);
}
const multi={};for(const a of all.values()){const p=a.toString(2).replace(/0/g,"").length;multi[p]=(multi[p]||0)+1;}
const want=[[0,25300,3927,351820,1992628],[1,25875,5219,80227,1992628],[2,22000,3334,1669389,1992628],[3,22500,3871,1976462,1992628],[4,35420,2544,1413972,1992628],[5,36225,2422,1640675,1992628],[6,30800,2414,1715349,1992628],[7,31500,2327,331587,1992628]];
if(JSON.stringify(stats)!==JSON.stringify(want)||JSON.stringify(multi)!=='{"1":173550,"2":26255,"4":890}')throw Error('census');
console.log(stats,multi);

```
