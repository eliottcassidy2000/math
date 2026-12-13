# Two free A203069 rank directions: no extension of the first carry through 2^25

Fix the base rank-one kernel ⟨1⟩, whose identity-order successor coverage is 1/2. A rank-three kernel containing it has odd differences {1,a,b,c}, c=a XOR b XOR 1. Conversely any three distinct odd differences a,b,c≠1 satisfying that relation give such a kernel. The two extra dimensions are free on a given board exactly when all three of a,b,c are perfect: every sum they repair is composite. This is an exact finite criterion for the literal unordered-pair cost, not the distinct prime cache cost.

For q=2^n, all sums of odd difference d are d+2+2v with v any submask of (q−1) XOR d. Each sum has multiplicity 2^(popcount(d)−1) as unordered pairs. Consequently the perfect list is checked by the ordinary sieve through 2q, and testing pairs in the perfect list exhausts every possible triple (no prime distribution assumption or candidate-generation heuristic).

**No such triple exists through q=33,554,432**. The last three perfect-list sizes are 1,564, 2,099 and 2,746, and each unordered pair in each list was tested. The result allows additional carry words too; forbidding those only restricts the search. Widths 2 and 4 lack rank three, and at width 8 the sole rank-three kernel contains d=3, with prime sum 5.

For the separate finite optimization forbidding any new carry words, the least extra literal pair counts at widths 64, 128, 256, 512 and 262,144 are respectively **24, 16, 40, 32 and 11,264**. At the last width the unique minimizer adds odd differences 124859,245103,154325, with losses 0,0,11264. Counts need not be monotone as supports and sum sets vary. The unrestricted 64-row repair minimum is still 224. The finite exclusion does not prove an asymptotic positive cost for every way of adding two spare ranks or exclude a first zero at a larger width.

## Replays (JavaScript)

Zero-cost search through 2^25:

```js
function base(q) {
 const pr=new Uint8Array(2*q+1).fill(1);pr[0]=pr[1]=0;
 for(let i=2;i*i<pr.length;i++)if(pr[i])for(let j=i*i;j<pr.length;j+=i)pr[j]=0;
 const good=[];
 for(let d=1;d<q;d+=2){const f=(q-1)^d;let a=f;while(!pr[d+2+2*a]&&a)a=(a-1)&f;if(!pr[d+2+2*a])good.push(d);}
 return {pr,good};
} 

function scan(q){
 const {pr,good}=base(q),g=new Set(good);let count=0,m=q,best=[];
 let carry=good.filter(d=>(d&(d+1))===0),k=0,plus=[];
 for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++){
   const a=good[i],b=good[j],d=a^b^1;
   if(d<=b||!g.has(d))continue; count++;
   if((a&(a+1))&&(b&(b+1))&&(d&(d+1))){k++;if(d<m){m=d;best=[]}if(m===d)best.push([a,b,d]);if(plus.length<3)plus.push([a,b,d]);}
 }
 return {q,perfect:good.length,count,k,m,best,plus,carry};
}
const rows=Array.from({length:22},(_,i)=>1<<(i+4)).map(scan); if(rows.some(r=>r.count)) throw Error('free two-rank extension'); console.log(rows);
```

Extra pair-cost minimization with no new carry words. In the order of nondecreasing per-difference cost (then numerical order), a sorted triple must cost at least three times its first cost, and at least its first cost plus twice its second cost. The bounds used below therefore prune no better solution.

```js
function ctz(x){return 31-Math.clz32(x&-x)}
function pc(w){let k=0;while(w){k++;w&=w-1;}return k}
function scan(q) {
 let pr=new Uint8Array(2*q+1).fill(1);pr[0]=pr[1]=0;
 for(let i=2;i*i<pr.length;i++)if(pr[i])for(let j=i*i;j<pr.length;j+=i)pr[j]=0;
 const a=[], cost=new Int32Array(q).fill(1e9);
 for(let d=3;d<q;d+=2)if(d&(d+1)){
  let f=(q-1)^d, p=0;
  for(let x=f;;x=(x-1)&f) {p+=pr[d+2+2*x];if(!x)break;}
  cost[d]=p*2**(pc(d)-1);a.push(d);
 }
 a.sort((d,e)=>cost[d]-cost[e]||d-e);let best=1e9,rows=[],cnt=0;
 for(let i=0;i<a.length;i++){
  const d=a[i];if(3*cost[d]>best)break;
  for(let j=i+1;j<a.length;j++){
   const e=a[j];if(cost[d]+2*cost[e]>best)break;
   const f=d^e^1,b=cost[d]+cost[e]+cost[f];
   if(cost[f]<cost[e]||(cost[f]===cost[e]&&f<=e)||b>best)continue;
   if(b<best){best=b;rows=[];cnt=0;}cnt++;if(rows.length<10)rows.push([[d,e,f],[cost[d],cost[e],cost[f]]]);
  }
 }return {q,best,cnt,rows};
}
console.log(Array.from({length:15},(_,i)=>1<<(i+4)).map(scan));
```
