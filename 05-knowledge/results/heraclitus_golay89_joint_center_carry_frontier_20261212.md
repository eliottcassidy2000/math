# Golay(89): the exact joint off-center / centroid-carry frontier

Dec. 12, 2026. **FINITE-EXACT over all words and all binary bracketings.** Combines two deliberately different costs: [off-center joins](heraclitus_golay89_off_center_join_metric_20261212.md) and [changes of the centroid sum](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34). Leaves are the eleven nonzero centered pair factors; intermediate syndromes retain their actual decoded centroid, with no rephasing.

For a join x·y, write O=1 if the output has nonzero center, and C=1 if its center is not the sum of the two input centers modulo 23. Sum these separately across the whole tree. They are not equivalent: a costly carry can happen at a centered output, and an off-center output can propagate a preexisting centroid without a carry.

## Exact Pareto frontier

The table lists nondominated **(C,O)**, with the shortest realizing leaf count in square brackets for each entry. This is a two-cost frontier with leaf count as a tie-break, not an asserted three-objective frontier.
```
decoded support      exponent       (carries, off-center joins) [shortest leaf count]
{0}                         0       (2,12)[14], (3,9)[11], (4,7)[11]
{1,22}                      1       (0,0)[1]
{0,1,22}                 1151       (2,11)[13], (3,6)[8], (4,5)[8]
{1,2,20}                 1008       (2,4)[6]
{1,3,19}                   79       (2,4)[6], (3,3)[5]
{1,4,18}                 1415       (2,4)[6]
{1,5,17}                 1917       (2,10)[12], (3,7)[9], (4,6)[9]
{1,7,15}                  177       (2,3)[5], (3,2)[4]
{5,7,11}                 1939       (2,4)[7]
```
The Frobenius rotation preserves both costs because it doubles every centroid simultaneously, so the table covers all 89 centered syndromes.

## Finite certificate that handles arbitrarily long words

Use states (e,c), where e is the exponent modulo 2047 and c the **exact** integral carry count, 0≤c≤4. A join adds the exponents and the two carry counts, plus the decoded-centroid carry bit for that join. Paths with higher carry count can be ignored for this calculation because it never decreases toward the root. Optimize (off-center cost, leaf count) by the same label-setting proof as in the earlier metric: by positivity of leaf counts, a parent score is strictly greater than either child in lexicographic order, and a new settled state only needs to be joined with already settled ones including itself. This is not a bound on leaves. Entries with c>4 cannot give nondominated (C,O): for every centered state its previously verified unconditional minimum O occurs at some c≤4 in the table. Thus restriction to these 10,235 states computes the full two-cost frontier.

## Replay

```js
const mod=(x,m=23)=>(x%m+m)%m,g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a>>11)a^=g;}return r;};
const Z=[1];for(let i=1;i<23;i++)Z.push(mul(Z.at(-1),2));
const M=2047,z=Z[1]^Z[22],log=new Map();for(let i=0,x=1;i<M;i++,x=mul(x,z))log.set(x,i);
if(log.size!==M)throw Error("not primitive");
const P=Array.from({length:11},(_,i)=>1<<i),C=new Set([0,...P]),reps=[];
for(const t of [[0,1,22],[1,2,20],[1,3,19],[1,4,18],[1,5,17],[1,7,15],[5,7,11]])reps.push([t,log.get(t.reduce((x,i)=>x^Z[i],0))]);
for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){const k=mod(-i-j);if(k>j)C.add(log.get(Z[i]^Z[j]^Z[k]));}
if(C.size!==89)throw Error("center");

const center=new Int8Array(M).fill(-1);
function record(x,a){const i=log.get(x);if(i===undefined||center[i]!==-1)throw Error("not unique");center[i]=mod(a);}
for(let i=0;i<23;i++){record(Z[i],i);for(let j=i+1;j<23;j++){
 record(Z[i]^Z[j],12*(i+j));for(let k=j+1;k<23;k++)record(Z[i]^Z[j]^Z[k],8*(i+j+k));
}}
if(center.includes(-1))throw Error("incomplete");

function pareto(cap=4){
 const N=M*(cap+1),off=new Int32Array(N).fill(10000000),len=new Int32Array(N).fill(10000000),done=new Uint8Array(N),queue=[];
 for(const t of P){off[t]=0;len[t]=1;}
 for(let i=0;i<N;i++){
  let v=-1;for(let u=0;u<N;u++)if(!done[u]&&off[u]<10000000&&(v<0||off[u]<off[v]||off[u]===off[v]&&len[u]<len[v]))v=u;
  if(v<0)break;done[v]=1;queue.push(v);
  const j=v%M,b=(v-j)/M;
  for(const u of queue){if(u>=M*(cap-b+1))continue;const k=u%M,a=(u-k)/M,w=(k+j)%M,c=a+b+Number(center[w]!==mod(center[k]+center[j]));
   if(c>cap)continue;const si=w+M*c,o=off[u]+off[v]+Number(center[w]!==0),l=len[u]+len[v];
   if(o<off[si]||o===off[si]&&l<len[si]){if(done[si])throw Error("fixed");off[si]=o;len[si]=l;}
  }
 }
 return e=>Array.from({length:cap+1},(_,c)=>[c,off[e+M*c],len[e+M*c]]);
}
const get=pareto();
for(const [t,e] of [[["singleton"],0],[["pair"],1],...reps])console.log(t,e,get(e));
```
