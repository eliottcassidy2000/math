# Three million primes: exact cap-six frontier and seven late-wall witnesses

The [one-million-prime certificate](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) cannot be extended on its depth-141 row indefinitely by adding witnesses: the cap-six **premise** already fails at prefix 1,094,422. The offending interior cell is 12, with ancestral cone ending at prime 17,051,887. The leading 1 has not failed. The same obstruction still prevents extending the depth-150 row beyond prefix 1,094,421.

A direct sieve and fold checks the early wall on the first **3,000,000** primes (ending at 49,979,687). The first cap-eight row is at depth 159 and first cap-six at 161. The [cap-six interval certificate](https://github.com/eliottcassidy2000/math/blob/e3fce0e0086208ee01ec8be91124023dd85bc9b6/research/ramanujan_gilbreath_cap_six_minimal_interval_wall_certificate_20261215.md) then checks the rest of the finite wall. Given cap and parity, the optimal positive coordinate certificate reads exactly seven heights: five initial forced coordinates 0 through 4, and two separator sites 5 and 45 (both actual wall-row off-wall heights 2). The 25 minimal hulls are covered by those two separator sites; greedy interval stabbing produces that minimum. The 1.5-, 2-, and 3-million prefixes have the same entry depths and same witness coordinates. For an extension of this *same supplied* cap-six row, coordinate 45 would handle later blocks of length at most 46. Neither this cap-six premise nor the gap condition is asserted for the infinite prime tape.

**Sharper cap, separate read model.** [The independent five-million follow-up](https://github.com/eliottcassidy2000/math/blob/af327b694ff62e649212d1824721c5bbb4390e86/research/gilbreath_cap_four_five_million_prime_prefix_and_all_prefix_certificates.md) verifies that the actual depth-161 row in the three-million fixture has cap **four**, not merely at most six. Under this stronger promise and the same supplied parity, the five initial zero checks alone suffice: site 5 is already forced to be 2 in the undivided row. The seven-read optimum above is for the weaker cap-six promise. The exact depth-141 frontier is unchanged.

## Exact frontier, not just several sample prefixes

For a fixed checked depth t scan from the wall until the first off-wall cell above the target cap. If its zero-based column is j then its ancestral cone needs j+t+1 primes. Therefore j+t is the largest passing prefix on that row. A later cell cannot lower the passing-prefix length. This computes the exact frontier for all nested finite prefixes during the same forward run, not a separate fold per prefix or a dropout law starting from an already capped row.

| Depth t | Largest prefix at cap six | Last prime in passing prefix | First offending height in the longer row |
| ---: | ---: | ---: | ---: |
| 139 | 733,716 | 11,116,099 | 8 |
| 140 | 733,719 | 11,116,151 | 8 |
| 141–153 | 1,094,421 | 17,051,707 | 12 at depth 141 |
| 154 | 1,094,422 | 17,051,887 | 8 |
| 155–156 | 1,319,945 | 20,831,323 | 10 at depth 155 |
| 157–160 | 1,319,949 | 20,831,621 | 10 at depth 157 |
| 161 | ≥3,000,000 | 49,979,687 checked | none in scan |

The fixed-anchor trace has a block of length 25 at absolute Pascal time 1,451,839, reflected in the cap-six clock as relative time 1,451,678. This is the same run as [the separate fixed-anchor scan](https://github.com/eliottcassidy2000/math/blob/b156bbe7021284588b618dda9ed27d92d4f73ebb/research/ramanujan_gilbreath_fixed_anchor_dyadic_prime_seams_20261215.md), with 24 zeros after the leading odd tick.

## Parity does not have to be recomputed at each handoff

Let b_i=(p_(i+1)−1)/2 mod 2, where p_0=2 and p_1=3. For any prime-row fold depth t≥1, the off-wall even heights divided by two have ordinary parity D₂^t b, where D₂ is adjacent XOR: subtracting two odd primes and dividing by two first gives adjacent differences of their integer half-labels, and absolute value thereafter does not change parity. Hence the anchor Pascal parity diagonal of that divided row is the suffix at t of the single original trace Z_j=(D₂^j b)_0. The replay cross-checks the suffix against a separate transform of the divided capped row at all four handoffs. No exact high-height information is supplied by this identity, but no second parity derivation from a later magnitude row is necessary when trying another candidate depth.

## Replay

This uses dense integer differences up to cap entry, not a claimed cheaper certificate for entry. The last cap-six step and interval checks avoid replaying the quadratic remaining triangle.
```js
function run(goals=[1000000,1500000,2000000,3000000],limit=51000000){
 const sieve=new Uint8Array((limit>>1)+1), n=goals.at(-1);
 for(let p=3;p*p<=limit;p+=2)if(!sieve[p>>1])for(let b=p*p;b<=limit;b+=2*p)sieve[b>>1]=1;
 const a=new Uint16Array(n-1),P=new Uint32Array(n),tips=[],front=[];P[0]=2;
 let count=1,last=2;for(let p=3;count<n&&p<=limit;p+=2)if(!sieve[p>>1]){a[count-1]=p-last;P[count]=p;last=p;count++;if(goals.includes(count))tips.push(p);}
 if(count!==n)throw Error("sieve limit");
 const rows=goals.map((n,i)=>({n,last:tips[i]}));const Z=Uint8Array.from(P.subarray(1),p=>(p>>1)&1);for(let m=1;m<Z.length;m*=2)for(let b=m;b<Z.length;b+=2*m)for(let i=b;i<Math.min(b+m,Z.length);i++)Z[i]^=Z[i-m];
 function certificate(a,len,depth){
  const X=Uint8Array.from(a.subarray(1,len),v=>v/2), q=X.map(x=>x&1),last=new Int32Array(X.length);
  for(let i=0,s=-1;i<X.length;i++){if(X[i]===1||X[i]===2)s=i;last[i]=s;}
  for(let m=1;m<X.length;m*=2)for(let b=m;b<X.length;b+=2*m)for(let i=b;i<Math.min(b+m,X.length);i++)q[i]^=q[i-m];
  for(let i=0;i<q.length;i++)if(q[i]!==Z[i+depth])throw Error('anchor parity mismatch');
  let prv=-1,init=-1,max=0,r=-1,hits=[],records=[],contains=0,denseHigh=0;
  function block(j,stop){const L=stop-j;if(j<0){init=stop;for(let i=0;i<init;i++)if(X[i]>1)throw Error("initial failure");return;}
   if(L>max){records.push([j,L]);for(let i=max;i<L;i++)if(r<i){r=last[i+j];if(r<i)throw Error("bad hull");hits.push(r);}max=L;}
   for(let i=0;i<L;i++)if(last[i+j]<i)throw Error("uncovered clock");
  }
  for(let i=0;i<q.length;i++)if(q[i]){contains++;block(prv,i);prv=i;}
  block(prv,q.length);
  return {init,max,hits,reads:init+hits.length,lastRecord:records.at(-1),recordCount:records.length,oddTimes:contains,hitValues:hits.map(i=>2*X[i])};
 }
 for(let t=1;rows.some(o=>o.cap6==null);t++){
  if(a[0]!==1)throw Error("wall failure "+t);
  if(t>=139){
   for(const cap of [8,6]){
    let j=1;while(j<n-t&&a[j]<=cap)j++;
    front.push({t,cap,maxPrefix:j+t,maxPrime:P[j+t-1],firstBad:j<n-t?{j,h:a[j],p:P[j+t]}:null});
   }
  }
  let h=0,m=1;
  for(const o of rows){const L=o.n-t;for(;m<L;m++)if(a[m]>h)h=a[m];if(h<=8&&o.cap8==null)o.cap8=t;
   if(h<=6&&o.cap6==null){o.cap6=t;o.cert=certificate(a,L,t);}
  }
  for(let i=0,iEnd=n-t-1;i<iEnd;i++){const d=a[i]-a[i+1];a[i]=d<0?-d:d;}
 }
 return {rows,front};
}
console.log(JSON.stringify(run(),null,2));
```
