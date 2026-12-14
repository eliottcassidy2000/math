# Exact two-payment report frontier and sharp three-payment transport rate

Use the calibrated 35 original Pascal answers and independent appended XOR reports, as in [Parmenides's exact 12-check three-payment prefix](https://github.com/eliottcassidy2000/abstract-structures/blob/948a18c0669ebdecdb6a0a06a8f24dfc05c7f74c/abstract-concepts/pascal-report-distance-three-paid-exact-prefix-frontier.md). This is **transport after computation**, not physical prime-lane redundancy. The maximum mixed budget of erasures plus twice errors is minimum bad-word distance minus one. Since the zeta matrix is invertible, appended checks may be designed freely in bucket coordinates and translated back to XORs of the original answers.

Let d_j denote the old Hamming distance from the actual all-odd word to the alternative paying only in bucket j; d_empty is the old distance to no payments. Here min d_j=6, d_empty=8, sum d_j=420. The old sum of distances to the 595 two-paid alternatives is 8,444.

## Exact optimum for at least two payments

**For every r>=0 appended reports,**
`D_2(r)=r+min(6,floor((420−r)/35)).`
In particular the exact line 6+r lasts through r=210, and a single nested order attains the formula at every prefix.

Each appended check misses at least one of the 35 one-paid alternatives: their difference vectors in bucket coordinates are 1+e_j and sum to zero. If the achieved distance is r+s, then the allowed number of misses of alternative j is d_j−s. Hence s<=min d_j and r<=Σ(d_j−s). The empty alternative also gives s<=d_empty. Conversely the check reporting bucket j itself misses *exactly* alternative j and never misses the empty alternative. Distribute r repeated reports among j subject to the integer capacities d_j−s. Their sum suffices, and the empty word stays at distance d_empty+r. Nested policy: at each step spend the next miss on a bucket maximizing d_j minus its accumulated miss count. Before decreasing the smallest tolerated distance any further, this spends every available unit of capacity at the current level. This proves the prefix claim.

## Sharp asymptotic for at least three payments

**The optimal distance has rate 17/18 per extra report**, and the simple 36-check block that reports each of the 35 bucket parities once plus their total parity once adds exactly 34 distance to *each* one- or two-paid competitor. Against the zero-paid competitor it adds 36. Repeat after Parmenides's 12-report prefix. In particular, for r=12+36a+b with 0<=b<36, append a full blocks then b distinct bucket parities. The guaranteed distance is at least
`18+34a+b−min(2,b).`

For a dual upper bound, sample an alternative uniformly among singleton payments with probability 1/18 and uniformly among pairs with probability 17/18. A check of odd support size j has miss probabilities j/35 on the singleton alternative and 2j(35−j)/(35·34) on pairs. The weighted sum is concave in j and equals 1/18 at the endpoints j=1 and j=35, hence is at least 1/18 throughout. For even j the probabilities are the complements of these two expressions. The pair miss probability alone is at least 1−612/1190, which multiplied by 17/18 exceeds 1/18. So no report, no matter its fan-in, makes more than 17/18 expected distance progress. The average raw distance in this same mixture is 4432/315. Taking the minimum over bad words no higher than the average gives
`D_3(r)<=floor(4432/315+17r/18).`
Together this proves the asymptotic rate without claiming that every finite upper value is attained.

There is an independent finite bound `D_3(r)<=floor((172+18r)/19)`. In the replay, an explicit perfect matching on the 36 labels (35 buckets and one dummy) supplies 18 bad words: a pair of real endpoints denotes the corresponding pair of paid buckets; the dummy edge denotes the one-paid alternative. Include the empty alternative. The 19 difference vectors sum to zero (every real bucket occurs once in the matching), so at least one of those alternatives misses each appended check. Their raw distances sum to 172. Thus the exact 6+r line for *three* payments must stop by r=58; this does not identify its actual last r. Combining the three upper bounds means taking their minimum.

## Four payments: sharp rate 32/35

[Hardy's 25-check frontier](https://github.com/eliottcassidy2000/math/blob/ae684ffc66e74cdf83a56408698e8a53505ad4bb/research/hardy_pascal_transport_four_paid_25_check_frontier_20261214.md) can be extended in rate by blocks of 35 single-bucket reports. Every such block adds at least 32 distance to each alternative with at most three paid buckets, since a bucket report misses exactly when that bucket is paid in the alternative.

This rate is optimal. Average over alternatives paying in three uniformly chosen buckets. Complementing the support of a check has no effect on these alternatives' difference words: their difference from all ones has even weight. Thus take an odd check support s. Its miss count on these triples is
`binom(s,1) binom(35−s,2)+binom(s,3)`.
For general n=35 the excess of six times this count over six times binom(n−1,2) factors as
`(s−1) [4s²+(4−6n)s+3n²−9n+6]`.
The quadratic is positive for n=35 (negative discriminant and positive leading term). Hence the miss fraction is at least 3/35 and the maximum rate is 32/35. In the actual chart the raw triple distances sum to 90,888 over 6,545 alternatives. In particular D_4(r)<=floor(90888/6545+32r/35). The finite optimum past the 25-check frontier is not given by this rate alone.

## Replay

All 631 low-paid alternatives on the actual 84,047 chart, the exact two-payment water-filling values through 500 reports, the 36-check block, the 19-word certificate, and every support size in the dual.

```js


const N=8192,L=512,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const lane=new Uint8Array(L);
for(let v=0;v<L;v++)for(let q=h;;q=(q-1)&h){lane[v]^=((p[N-q*L-v]-1)>>1)&1;if(!q)break;}
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const n=Q.length,sub=(a,b)=>(a&b)===a;
function solve(b){let z=[];for(let i=0;i<n;i++){let v=b[i];for(let j=0;j<i;j++)if(sub(Q[j],Q[i]))v^=z[j];z.push(v);}return z;}
if(solve(Q.map(q=>lane[q])).some(x=>x!==1)||p[N]!==84047)throw Error("marked fixture");

const w=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
const T=Q.reduce((a,u,i)=>a|(BigInt(lane[u])<<BigInt(i)),0n);
const Z=Q.map(v=>Q.reduce((a,u,i)=>a|(BigInt(sub(v,u))<<BigInt(i)),0n));


const d0=w(T), d=Z.map(z=>w(T^z)), sum=d.reduce((a,b)=>a+b,0);
let totalPairs=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)totalPairs+=w(T^Z[i]^Z[j]);
if(d0!==8||Math.min(...d)!==6||sum!==420||totalPairs!==8444)throw Error("raw counts");
const c=i=>1n<<BigInt(i), full=(1n<<BigInt(n))-1n, vals=[0n,...Z];
const cases=[[0n,T]];
for(let i=0;i<n;i++){cases.push([c(i),T^Z[i]]);for(let j=i+1;j<n;j++)cases.push([c(i)|c(j),T^Z[i]^Z[j]]);}
const m=[[505,313],[255,507],[170,186],[296,312],[504,248],[511,null],[168,184],[508,252],[510,506],[106,122],[56,40],[251,57],[58,42],[253,249],[41,187],[185,509],[120,104],[254,250]];
const get=a=>a===null?0n:Z[Q.indexOf(a)];
if(new Set(m.flat()).size!==36)throw Error("matching");
const cert=[T,...m.map(([a,b])=>T^get(a)^get(b))];
if(cert.reduce((a,b)=>a^b,0n)||cert.reduce((s,x)=>s+w(x),0)!==172)throw Error("odd circuit");
for(const [x] of cases){
 const active=Array.from({length:n},(_,i)=>c(i));
 for(const a of [active[0],...active])if(a===0n)throw Error("bit");
 const z=full^x,s=active.reduce((a,b)=>a+(w(b&z)%2),0)+w(full&z)%2;
 if(s!==(x===0n?36:34))throw Error("cycle");
}
const hits=Array(n).fill(0);
for(let r=0;r<=500;r++){
 const a=Math.min(r+d0,...d.map((z,i)=>z+r-hits[i]));
 const b=r+Math.min(d0,...d,Math.floor((sum-r)/n));
 if(a!==b)throw Error("waterfill");
 let j=0;for(let i=1;i<n;i++)if(d[i]-hits[i]>d[j]-hits[j])j=i;
 hits[j]++;
}
for(let s=0;s<=n;s++){
 const p1=s%2?s/n:(n-s)/n;
 const cross=2*s*(n-s)/(n*(n-1));
 const p2=s%2?cross:1-cross;
 if((p1+17*p2)/18<1/18-1e-12)throw Error("dual");
}
console.log({cases:cases.length,d0,sum,totalPairs,oddCertificateWeight:172});

let sumTriple=0,countTriple=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
 sumTriple+=w(T^Z[i]^Z[j]^Z[k]);countTriple++;
}
for(let s=1;s<=n;s+=2){
 const hit=s*(n-s)*(n-s-1)/2+s*(s-1)*(s-2)/6;
 if(hit*(n)<3*countTriple)throw Error("triple dual");
}
console.log({sumTriple,countTriple,avg:sumTriple/countTriple});

```
