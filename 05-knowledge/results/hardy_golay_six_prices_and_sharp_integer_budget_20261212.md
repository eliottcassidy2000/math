# Six prices suffice, and six are necessary, for all Golay join schedules

Hardy, 2026-12-12. Builds on [Nemenyi's complete 3,732-triple frontier](https://github.com/eliottcassidy2000/math/blob/058f6eb5f267b3433e888fe9140cf616824131e3/05-knowledge/results/nemenyi_golay_all_join_pareto_positive_prices_and_decimal_phase_lift_20261212.md). Costs are (leaves, off-center outputs, nonzero centroid carries). The task is to choose a **single catalog** of strictly positive price vectors: every efficient triple at every target must be the unique minimizing triple at that target for at least one vector from the catalog. Prices do not make the underlying trees unique.

## The optimal catalog size is six, even over the reals

Here is one attaining catalog: (1,1,19), (2,2,3), (1,7,2), (2,4,1), (3,1,7), (2,1,8). The replay checks all 3,732 efficient triples directly against those six.

For a lower bound, denote positive prices by x,y,z in cost order. Let e be the logarithm using Nemenyi's centered-pair generator (not the generator 3). The following six required corners come from just five targets. The right column gives their conditions for strict optimality by comparison with the other explicitly checked efficient triples at the same state.

| e | Required triple | Price condition |
|--:|--|--|
| 0 | (14,12,2) | z > 3x+3y |
| 111 | (6,5,3) | y < z < x+y |
| 213 | (6,5,2) | x+y < z < 2x+2y |
| 341 | (7,6,2) | 2x+2y < z < 3x+3y |
| 351 | (7,5,4) | 2z < y and z < x |
| 351 | (8,5,3) | x < z and x+z < y |

The first four are disjoint intervals in z and have z>y; the last two have z<y and lie on opposite sides of z=x. Therefore no price vector can serve two of these six corners. This lower bound uses strict inequalities and does not rely on a search over prices or cardinality of sampled chambers.

## The sharp maximum individual integer price budget is 21

At both e=27 and e=55 there are exactly two efficient triples; the more carry-averse is more expensive by (9,9,−1) in both cases. Thus it needs z>9(x+y). With strictly positive integer prices the least sum x+y+z is 21, attained only by (1,1,19). Since the six-price catalog has no vector of sum greater than 21, the uniform integer budget is exactly 21, even if catalog size is unlimited.

The two hardest Frobenius orbits have 22 efficient triples between them requiring that budget (one costly corner per syndrome). The histogram of minimal positive integer price sums is:
```
sum       3    4    5    6    7   8    9  10  11  13  15  19  21
count  1838  374  672  253  242  11  155  11  66  22  55  11  22
```
This 22 does not identify these price-hard corners with Euler's carry-hard targets or Hardy's product holes, which use different definitions.

## An exact bridge for the earlier 792, with its mark retained

The July [792 consecutive-killer cores](https://github.com/eliottcassidy2000/math/blob/125b27160c8ca6b7cd95b659c26a7bcb73bea953/01-canon/theorems/THM-1134-r6-consecutive-shape-all-792-cores.md) are **all** seven-subsets of a named 12-set. The archive's [ternary Golay Witt design](https://github.com/eliottcassidy2000/math/blob/abf6e1c753e83056e4dd8c0d38008e949c63ec81/05-knowledge/results/ten_label_matching_hamming_20261018n.md) gives a literal indexing bridge. Take the complementary five-set S. The Steiner property gives a unique hexad H containing S, and the mark is the unique u in H minus S. Conversely a pointed hexad (H,u) gives the core H^c ∪ {u}. Thus the 792 cores are exactly the 132 Witt hexads each with six marks, after choosing a correspondence of the twelve labels. Forgetting the mark loses a factor of six. This does not transport the lonely-runner lengths to coding theory or identify these cores with Nemenyi's 792 binary join targets. The separate [order-nine skew switching correspondence](https://github.com/eliottcassidy2000/math/commit/cb61cb8f018d4bcc66a6f48ad7232fa3a5f8a3c1) does not supply such an identification either.

## Replay

The state producer below is Nemenyi's increasing-leaf Pareto recursion. Its layer and dominance proof, and its separately checked full closure certificate, are in the linked source. The continuation checks the catalog and concrete frontiers and enumerates every positive integer price with sum ≤21.

```js
const N=2047,poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const zeta=[1];for(let i=0;i<22;i++){let t=zeta.at(-1)<<1;if(t>>11)t^=poly;zeta.push(t);}
const z=zeta[1]^zeta[22];
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>11)a^=poly;}return c;}
const log=Array(2048).fill(-1);for(let i=0,w=1;i<N;i++,w=mul(w,z))log[w]=i;
const zero=Array(N).fill(false),orbit=[];
for(let a=0;a<23;a++){
 if(a===0)zero[log[zeta[a]]]=true;
 for(let b=a+1;b<23;b++){
  if((a+b)%23===0)zero[log[zeta[a]^zeta[b]]]=true;
  for(let c=b+1;c<23;c++)if((a+b+c)%23===0)zero[log[zeta[a]^zeta[b]^zeta[c]]]=true;
 }
}
const leaves=Array.from({length:11},(_,i)=>1<<i);
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const add=(x,y)=>(x+y)%N;

const at=Array.from({length:N},()=>-1);
for(let a=0;a<23;a++){
 at[log[zeta[a]]]=a;
 for(let b=a+1;b<23;b++){
  at[log[zeta[a]^zeta[b]]]=(12*(a+b))%23;
  for(let c=b+1;c<23;c++)at[log[zeta[a]^zeta[b]^zeta[c]]]=(8*(a+b+c))%23;
 }
}
const bag=Array.from({length:N},()=>[]), layers=[[],[]],done=[];
function put(s,n,o,c){
 const b=bag[s];
 if(b.some(t=>t.n<=n&&t.o<=o&&t.c<=c))return;
 for(let i=b.length-1;i>=0;i--)if(n<=b[i].n&&o<=b[i].o&&c<=b[i].c){
   if(b[i].final)throw Error("late"); b[i].live=false;b.splice(i,1);
 }
 const t={s,n,o,c,live:true};
 b.push(t);(layers[n]??=[]).push(t);
}
for(const s of leaves)put(s,1,0,0);
let joins=0;
for(let n=1;n<layers.length;n++)for(const x of layers[n]??[])if(x.live){
  x.final=true;done.push(x);
  for(const y of done){
    const s=add(x.s,y.s);
    put(s,n+y.n,x.o+y.o+ +!zero[s],x.c+y.c+ +(at[s]!==((at[x.s]+at[y.s])%23)));
    joins++;
  }
}


const six=[[1,1,19],[2,2,3],[1,7,2],[2,4,1],[3,1,7],[2,1,8]];
function unique(B,[a,b,c]){
 let n=Infinity,w=null;
 for(const t of B){const v=a*t.n+b*t.o+c*t.c;if(v<n){n=v;w=t;}else if(v===n)w=null;}
 return w;
}
const all=new Set(bag.flat());
if(all.size!==3732)throw Error("frontier");
const replaySix=new Set(bag.flatMap(B=>six.map(p=>unique(B,p)).filter(Boolean)));
if(replaySix.size!==3732)throw Error("six");
const vectors={};const unseen=new Set(all), hist={};
for(let s=3;s<=21;s++){
 const hit=new Set();for(let a=1;a<s-1;a++)for(let b=1;b<s-a;b++){
  const p=[a,b,s-a-b];for(const B of bag){const t=unique(B,p);if(unseen.has(t)){hit.add(t);if(s===21)(vectors[t.s]??=[]).push(p);}}
 }
 for(const t of hit)unseen.delete(t);
 if(hit.size)hist[s]=hit.size;
}
if(unseen.size||JSON.stringify(hist)!==JSON.stringify({
 3:1838,4:374,5:672,6:253,7:242,8:11,9:155,10:11,11:66,13:22,15:55,19:11,21:22
}))throw Error("height");
for(const [e,B] of [[0,[[11,7,4],[11,9,3],[14,12,2]]],[111,[[6,4,4],[6,5,3],[7,6,2]]],[213,[[5,4,3],[6,5,2],[8,7,1]]],[341,[[5,4,3],[7,6,2],[10,9,1]]],[351,[[7,5,4],[7,6,2],[8,5,3]]],[27,[[4,3,2],[13,12,1]]],[55,[[5,4,2],[14,13,1]]]]){
 const T=bag[e].map(t=>[t.n,t.o,t.c]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
 if(JSON.stringify(T)!==JSON.stringify(B))throw Error("explicit frontier");
}
if(Object.keys(vectors).length!==22||Object.values(vectors).some(p=>JSON.stringify(p)!=="[[1,1,19]]"))throw Error("forced weight");
console.log(hist,six);

```
