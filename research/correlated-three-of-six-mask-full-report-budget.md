# The complete report-budget curve for the three-of-six mask

Continue [the unrestricted three-symbol optimum](https://github.com/eliottcassidy2000/math/blob/6b194300603d5446bb3ea2e997bb1c7b94c37afd/research/heraclitus_three_symbol_correlated_retention_mask_exact_optimum_20261215.md). An unknown uniform three-subset of six positions retains those labels, and the others are replaced from the null. With at most B metadata symbols, the maximum retained partner-score variance fraction is the following numerator divided by 300:
```
B:          1    2    3    4    5       6 through 20
numerator: 12   18   22   26   146/5   20+2B
```
At B≥20 the retained fraction saturates at 1/5 because some coordinate pairs were not both retained, even with the mask known. In particular *five* arbitrary symbols can do strictly better than any five-leaf decision tree of raw membership questions: the latter gives 29/300, not (146/5)/300. Four symbols do not yet separate the models. This is a score-variance statement, not a TV law.

## Cell envelope, exact packing and the first separation

For a cell C with s masks, let n_e count its members containing the pair e. Its contribution to the unnormalized numerator is Σ_e n_e²/s. Randomized metadata cannot improve on deterministic partitions: the perspective of the squared norm is convex in the fractional cell membership. The first three maxima are the previously proved no-metadata, binary and ternary results.

Two distinct masks intersect in at most two positions, so Σ_e n_e²≤s(s+2): the s diagonal terms contribute 3s, and distinct ordered masks contribute at most one each. Equality means every two different masks in the cell intersect in two positions. All equality cells here have size at most four. Their subsets are equality cells as well. The six-cell witness in the replay therefore supplies every optimum from six to twenty by splitting cells, adding two to the numerator per split.

For the four- and five-symbol curves, enumerate the maximum squared norm at each single cell size, with no partition search:
```
s = 0,…,20:
0,3,8,15,24,31,42,51,62,75,90,99,110,123,138,151,168,183,200,219,240
```
For four cells, the only size profile whose envelope reaches 26 is (4,4,6,6), with equality throughout. Exact packing gives 135 such partitions (symbols unordered). For five cells, only (4,4,4,4,4) and (3,4,4,4,5) can reach 146/5. In the all-four case, to beat 146/5 one needs at least three maximal four-cells: every nonmaximal four-cell loses at least 1/2 because the squared norm has even parity. Checking the 390 disjoint triples of maximal four-cells leaves raw norm at most 44 across the last two cells, so the score is at most 29. The (3,4,4,4,5) envelope is exactly 146/5 and the replay supplies a partition attaining it.

For raw-question trees, a node is the remaining set of feasible masks. Its value at one leaf is the cell score; at b leaves it is the maximum sum over a nontrivial named membership split and a division of b between the children. This recurrence covers every adaptive raw-question tree and gives 26,29,32 for four, five and six leaves. The five-symbol separation is therefore not a choice between two different adaptive orders of named positions. This complements the [prior raw-query slice recurrence](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-correlated-retention-mask-budget-raw-queries.md): arbitrary symbols can encode one joint cell without traversing a membership decision tree.

## Replay on all 20 masks

```js
const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k;};const t=[],e=[];for(let i=0;i<64;i++){if(pc(i)===3)t.push(i);if(pc(i)===2)e.push(i);}
const max=Array(21).fill(0), winners=Array.from({length:21},()=>[]),C=new Int8Array(15),hit=t.map(m=>e.flatMap((x,j)=>(m&x)===x?[j]:[]));
let g=0,s=0,f=0;for(let i=1;i<1<<20;i++){
 const z=i^(i>>1),b=z^g,j=31-Math.clz32(b),h=z&b?1:-1;g=z;s+=h;
 for(let p of hit[j]){f+=2*h*C[p]+1;C[p]+=h;}
 if(max[s]<f){max[s]=f;winners[s]=[];}if(max[s]===f)winners[s].push(z);
}

function partitions(prefix,left,k,visit){
 if(k===0){if(left===0)visit(prefix);return;}
 for(let x=prefix.at(-1)??1;x*k<=left;x++)partitions([...prefix,x],left-x,k-1,visit);
}
function candidates(b,threshold){
 const out=[];
 partitions([],20,b,s=>{
   const P=s.reduce((x,y)=>x*y,1);
   if(5*s.reduce((a,j)=>a+max[j]*P/j,0)>=threshold*P)out.push(s.join(','));
 });
 return out.sort().join(';');
}
if(candidates(4,130)!=='4,4,6,6'||
   candidates(5,146)!=='3,4,4,4,5;4,4,4,4,4')throw Error("size envelope");

function cell(str){
 return str.split(' ').reduce((s,a)=>s|(1<<t.indexOf([...a].reduce((j,i)=>j|(1<<(i-1)),0))),0);
}
function exact(cells,num,den=1){
 let seen=0;
 const z=cells.map(cell),P=z.reduce((p,w)=>p*pc(w),1);
 let v=0;
 for(const w of z){if(seen&w)throw Error("overlap");seen|=w;v+=norm(w)*P/pc(w);}
 if(seen!==((1<<20)-1)||den*v!==num*P)throw Error("witness");
}
function norm(m){const counts=Array(15).fill(0);for(let b=m;b;b&=b-1)for(const p of hit[31-Math.clz32(b&-b)])counts[p]++;return counts.reduce((s,k)=>s+k*k,0);}
const full=(1<<20)-1;
let cap=0,triples=0;
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++)for(let k=j+1;k<30;k++){
 const [a,b,c]=[i,j,k].map(i=>winners[4][i]);
 if((a&b)||(a&c)||(b&c))continue;triples++;
 const r=full^(a|b|c);
 for(let d=r;d;d=(d-1)&r)if(pc(d)===4)cap=Math.max(cap,norm(d)+norm(r^d));
}
if(triples!==390||cap!==44)throw Error("five fours");
let found=0;
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++){
 const [a,b]=[winners[4][i],winners[4][j]];if(a&b)continue;
 for(const c of winners[6])if(!(c&(a|b))){
  const d=full^(a|b|c);if(c<d&&winners[6].includes(d))found++;
 }}
if(found!==135)throw Error("four partitions");
exact(["123 124 134","234 235 245 345","125 135 145 156","126 236 246 256","136 146 346 356 456"],146,5);
exact(["123 124 134 234","125 135 145 156","235 236 256 356","245 246 456","345 346","126 136 146"],32);

const pos=Array.from({length:6},(_,i)=>t.reduce((s,n,j)=>s|((n>>i&1)<<j),0));
function score(mask){let a=new Uint8Array(15),val=0,n=0;for(let x=mask;x;x&=x-1){n++;for(const e of hit[31-Math.clz32(x&-x)])val+=2*a[e]+++1;}return val/n;}
const mem=new Map();function opt(m,k){if(k===1)return score(m);if(k>pc(m))return -Infinity;const y=[m,k].join(',');if(mem.has(y))return mem.get(y);let best=-Infinity;for(const p of pos){let a=m&p,b=m^a;if(!a||!b)continue;for(let i=1;i<k;i++)best=Math.max(best,opt(a,i)+opt(b,k-i));}mem.set(y,best);return best;}
if([4,5,6].map(i=>opt(full,i)).join()!=="26,29,32")throw Error("raw");
```
