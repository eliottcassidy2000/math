# Sharp contiguous-XOR fault prices for two finite cap-six walls

This is the interval-restricted companion to [the arbitrary-XOR wall certificate](https://github.com/eliottcassidy2000/math/blob/fadb096163e5af5f01b56cbce0e051a5cc6f4a45/research/nemenyi_gilbreath_cap_six_wall_xor_certificate_exact_code_length.md) and the [prefix graph for a singleton apex](https://github.com/eliottcassidy2000/math/blob/c43c7eeaae3a2e675422c157276569927e91a3a6/research/weil_gilbreath_singleton_apex_interval_xor_fault_cost.md). We require distinguishing one specified safe row from **every unsafe capped row of the supplied parity**. Unlike a fixed witness-recovery protocol, the alternative unsafe row may change any high bits. We do not protect the supplied cap, ordinary parity, or early wall check.

For each site write the separator indicator b_i, known to be the high bit or its complement once ordinary parity is supplied. The late-wall test for these two fixtures (no extra initial forced heights) is that every required interval J=[l,u] contains a separator. Let P_j be the reference row's prefix XOR of the b_i. In the boundary interval [l,u+1], form terminal sets A_J={j:P_j=0} and B_J={j:P_j=1}. Both are nonempty.

**Exact terminal-cut characterization.** Each contiguous XOR query is an edge between prefix boundaries; known affine offsets convert high-bit queries to separator queries. To make J empty, the changed-row separator prefix bits must be constant on [l,u+1]. Thus the *difference* of prefix vectors must separate A_J and B_J, in either orientation. Its read difference is precisely the corresponding graph cut. Conversely every such cut gives an allowed capped row with no separator in J; it can be complemented to ground the first prefix boundary. So with e wrong reads and s known erasures the exact criterion is that every A_J–B_J terminal min-cut has size at least D=2e+s+1. This is a reference/unsafe separation test, not an assumption that all safe rows get decoded.

## Equal sharp lower and upper bounds

A prefix vertex w is forced if changing only its prefix bit makes some required interval empty. Any bank then has degree ≥D at w. If there is another required interval whose entire prefix range is disjoint from the forced vertices, the cuts given by its two terminal sets separately imply **at least 2D additional incidences** outside the forced set. An edge between the two sets counts twice in that incidence bound. Thus with f forced vertices, any bank takes at least ceil((f+2)D/2) reads.

For a sufficient construction, select prefix sites meeting both reference colors in every interval. Within each color's sorted prefix sites, the eligible sites for one interval form a contiguous interval; ordinary greedy stabbing for the two colors separately gives a minimum such selection. Put a [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) with edge connectivity D on the selected prefix sites. Every required terminal cut separates some selected pair, hence costs ≥D. When 2≤D<selected count this uses ceil(selected count·D/2) distinct interval queries.

| supplied prefix | forced vertices | one choice of selected prefix sites, by color | disjoint late interval on row coordinates |
|---|---|---|---|
| 10,000 primes, depth 56 | 0,1,2,3,4,5,6,7 | (0,3,4,7,932); (1,2,5,6,275) | [13,2834] |
| 1,000,000 primes, depth 141 | 0,1,2,3,5 | (0,3,23); (1,2,5,25) | [21,895375] |

The selected counts are exactly f+2. Thus for **one erasure** the sharp prices are 10 and 7 contiguous XORs. For **one wrong answer** they are 15 and 11. More generally the formulas are 5D and ceil(7D/2) for 2≤D≤9 and 2≤D≤6 respectively. This closes the interval-restricted question on these supplied fixtures, not just protecting the listed witness coordinates. By comparison the arbitrary XOR prices for one wrong answer are 9 and 7, and individually repeating the clean witnesses takes 15 and 12. The extra freedom in the million-prime case is the cut across the late interval, not being able to collect a single noisy height directly.

The replay computes the exact same capped rows as [the million-prime witness scan](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md). It reports the selected colored endpoints, tests that they meet every interval in both colors, and identifies forced vertices by direct separator tests. This is the finite wall at supplied prime counts; no extrapolation to unbounded cap or bounded parity gaps is made.

```js
const N=15485863, composite=new Uint8Array(N+1), primes=[];
for(let p=2;p*p<=N;p++)if(!composite[p])for(let n=p*p;n<=N;n+=p)composite[n]=1;
for(let n=2;n<=N;n++)if(!composite[n])primes.push(n);
function sample(n){
 const a=Int32Array.from(primes.slice(1,n),(p,i)=>p-primes[i]);let len=a.length,t=1;
 while(true){
  if(a[0]!==1)throw Error("wall "+t);
  let capped=true;for(let i=1;i<len;i++)if(a[i]>6){capped=false;break;}
  if(capped)break;
  for(let i=0;i<len-1;i++)a[i]=Math.abs(a[i+1]-a[i]);len--;t++;
 }
 const b=Array.from(a.subarray(1,len),x=>x/2), q=Uint8Array.from(b,x=>x&1);
 for(let stride=1;stride<b.length;stride*=2)for(let i=0;i<b.length;i++)if(i&stride)q[i]^=q[i^stride];
 const odd=[];for(let i=0;i<b.length;i++)if(q[i])odd.push(i);odd.push(b.length);
 if(odd[0]!==0)throw Error("fixtures should have no forced initial bits");
 let max=0;const ints=[];
 for(let i=0;i+1<odd.length;i++){const j=odd[i],length=odd[i+1]-j;for(let l=max;l<length;l++)ints.push([l,l+j]);max=Math.max(max,length);}
 const S=Uint8Array.from(b,x=>+(x===1||x===2)), last=new Int32Array(b.length);
 for(let i=0,x=-1;i<b.length;i++){if(S[i])x=i;last[i]=x;}
 const hits=[], pack=[];
 for(const [l,u] of ints.sort((a,b)=>a[1]-b[1]))if((hits.at(-1)??-1)<l){
   const h=last[u];if(h<l)throw Error("missing witness");
   hits.push(h);pack.push([l,u]);
 }
 // Packs need only be disjoint after deleting non-separator sites.
 const used=new Set;for(const [l,u] of pack)for(let j=l;j<=u;j++)if(S[j]){if(used.has(j))throw Error("packing overlap");used.add(j);}
 const tags=hits.length===4?[3,5,6,7]:[3,5,6,9,14];
 const s=hits.length===4?3:4, masks=hits.map((_,i)=>1<<i);
 for(let j=0;j<s;j++)masks.push(tags.reduce((m,t,i)=>m|((t>>j&1)<<i),0));
 let d=masks.length;for(let m=1;m<1<<hits.length;m++){
  let weight=0;for(const query of masks){let v=m&query,bit=0;while(v){v&=v-1;bit^=1;}weight+=bit;}
  d=Math.min(d,weight);
 }
 if(d!==3||new Set(masks).size!==masks.length)throw Error("bad code");
 return {n,depth:t,last:primes[n-1],ints:ints.length,hits,pack,selected:(()=>{const sums=new Uint8Array(S.length+1);for(let i=0;i<S.length;i++)sums[i+1]=sums[i]^S[i];const bins=[0,1].map(c=>{let last=-1,V=[];for(const [lo,ru] of ints){if(last>=lo)continue;let j=ru+1;while(j>=lo&&sums[j]!==c)j--;if(j<lo)throw Error('no mark');last=j;V.push(j);}return V;});const v=[...bins[0],...bins[1]];for(const [l,r] of ints)if([0,1].some(c=>!bins[c].some(x=>l<=x&&x<=r+1)))throw Error('no cover');return bins;})(),forced:(()=>{const R=new Set;for(const [l,u] of ints){const K=[];for(let j=l;j<=u;j++)if(S[j])K.push(j);if(K.length>2)continue;for(const q of [K[0],K[0]+1]){const A=[q-1,q].filter(x=>l<=x&&x<=u);if(A.length===K.length&&A.every((x,j)=>x===K[j]))R.add(q);}}return [...R].sort((a,b)=>a-b);})(),allIntervals:ints,masks,d};
}
console.log(sample(10000));console.log(sample(1000000));
```
