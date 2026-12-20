# Interior prime anchors repair the lost-test obstruction for coarse period-four seams

For the [nineteen local seams](https://github.com/eliottcassidy2000/math/blob/268b2530a21bbd023bb4ff31bb2df6642837dfe8/research/gauss-gilbreath-period-four-five-test-optimal-common-wheel.md), a test can be either a shared divisibility modulus or a named interior prime required to occur in its window. An anchor is an extra observation, not inferred from the coarse band. A completion fails an anchor if it skips the named prime. Test omissions are detectable omissions, not arbitrary changes to reported data.

**Exact finite optima when both types cost one test:** five with no omissions, fourteen with one omission, and **twenty-five with two omissions**. Three omissions remain impossible. One omission at total cost fourteen can be handled with seven shared moduli **{3,5,7,11,23,47,229}** and seven named anchors, so the smallest possible largest modulus drops from the prime-only figure 6,521,833 to **229**. Two omissions force four anchors and modulus 6,521,833, with a 25-test panel attaining both bounds. This concerns only the 19 finite records and does not certify renewal.

## Exact multicover

Given a false candidate, its rejecting tests are the odd prime divisors of its composite intermediate positions, together with actual interior primes absent from that candidate. To tolerate e omitted tests every false candidate needs at least e+1 distinct rejecting tests. The 174 false candidates have minimum rejecting set size three in this hybrid menu. For example at start 19,565,393 a false word with rejection moduli {229,85,439} omits just prime 19,565,527. To cover it twice without 85,439, modulus 229 is mandatory, no matter how many other tests are purchased. Three covers force all three entries. A different false word needs all of {3,6,521,833,19,565,503} for three covers, showing the larger modulus is then unavoidable.

The exact integer search chooses any outstanding row of demand r and tries all r-element subsets of its unchosen rejecting tests. It propagates forced tests when just r choices remain, and prunes using disjoint-list lower bounds and total unmet demand divided by the largest remaining one-test gain. Cases with identical rejection lists are deduplicated; this does not change feasibility. This is an exhaustive check, not a greedy optimum claim. Below, negative entries in the proof ledger mean anchors, positive entries mean moduli.

A 14-test panel with largest modulus 229 has anchors 932,593; 932,609; 7,562,809; 7,562,839; 19,565,461; 19,565,503; 19,565,527. A 25-test optimum can use just the four anchors 932,593; 19,565,461; 19,565,503; 19,565,527.

## Replay

```js
function run(){
function pf(u){let D=[];for(let j=2;j*j<=u;j+=(j===2?1:2))if(u%j===0){D.push(j);while(u%j===0)u/=j}if(u>1)D.push(u);return D}
const prime=n=>{const z=pf(n);return z.length===1&&z[0]===n};
const apex=a=>{for(let b=a.slice();;){if(b.length===1)return b[0];b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));}}
let bad=[],good=[];
const SEAMS=[[25763,25873],[1453877,1453957],[2266427,2266519],[5056673,5056811],[5238007,5238083],[6728047,6728201],[7562777,7562869],[9743653,9743729],[10266241,10266371],[15434851,15434999],[15769517,15769631],[16783043,16783159],[17727727,17727799],[19334057,19334167],[19508077,19508261],[19565393,19565551],[192547,192629],[932521,932647],[12646891,12647009]];
for(const [x,y] of SEAMS){
 const P=[];for(let j=x;j<=y;j+=2)if(prime(j))P.push(j);
 const a=P.slice(1).map((p,i)=>(p-P[i])/2);
 const boxes=a.map(x=>x<3?[x]:[0,2].map(k=>3+4*Math.floor((x-3)/4)+((x-3)&1)+k));
 function walk(j,z,V,div){
  if(j===a.length){if(z===y){if(apex(V)!==1)bad.push([x,V,[...div].sort((a,b)=>a-b)]);else if(!div.size)good.push([x,V])}return;}
  for(let h of boxes[j]){let w=z+2*h;if(w>y)continue;let D=new Set(div);if(!prime(w))for(let p of pf(w))D.add(p);walk(j+1,w,[...V,h],D);}
 }
 walk(0,x,[],new Set());
}
return {bad,good};
}

function multi(rows,k){
 rows=[...new Map(rows.map(a=>[a.join(),a])).values()].sort((a,b)=>a.length-b.length);
 const N=rows.length,C=new Map();for(let i=0;i<N;i++)for(const p of rows[i]){if(!C.has(p))C.set(p,[]);C.get(p).push(i);}
 const used=new Set(),rem=new Int8Array(N).fill(k);
 function add(p){used.add(p);for(const i of C.get(p))rem[i]--}
 function sub(p){used.delete(p);for(const i of C.get(p))rem[i]++}
 let Q=[...C.keys()],best=[],nodes=0,visited=0;
 while(rem.some(x=>x>0)){let p,q=-1;for(const x of Q)if(!used.has(x)){let gain=C.get(x).filter(i=>rem[i]>0).length;if(gain>q){q=gain;p=x;}}if(!q)throw Error('coverage');add(p);best.push(p);}
 for(const p of best)sub(p);
 let rootlb=0;
 function rec(){
  nodes++;const forced=[];let forcedOk=true;
  while(true){let need=[];for(let i=0;i<N;i++)if(rem[i]>0){let a=rows[i].filter(p=>!used.has(p));if(a.length<rem[i]){forcedOk=false;break;}if(a.length===rem[i])need.push(...a);}
   if(!forcedOk||!need.length)break;for(const p of new Set(need)){add(p);forced.push(p);} }
  if(forcedOk&&used.size<best.length){
   let all=[];for(let i=0;i<N;i++)if(rem[i]>0){const a=rows[i].filter(p=>!used.has(p));all.push([a,rem[i],i]);}
   if(!all.length)best=[...used];
   else{
    all.sort((a,b)=>a[0].length-a[1]-(b[0].length-b[1])||b[1]-a[1]);
    let cov=new Set(),lb=0;for(const [a,r] of all)if(a.every(p=>!cov.has(p))){lb+=r;a.forEach(p=>cov.add(p));}
    const tt=all.reduce((s,x)=>s+x[1],0);let mx=0;
    for(const p of Q)if(!used.has(p))mx=Math.max(mx,C.get(p).filter(i=>rem[i]>0).length);
    lb=Math.max(lb,Math.ceil(tt/mx));
    if(nodes===1)rootlb=used.size+lb;
    if(used.size+lb<best.length){
      const [a,r]=all[0];a.sort((p,q)=>C.get(q).filter(i=>rem[i]>0).length-C.get(p).filter(i=>rem[i]>0).length);
      function choose(j,k){if(used.size>=best.length)return;if(!k){rec();return;}for(let i=j;i<=a.length-k;i++){add(a[i]);choose(i+1,k-1);sub(a[i]);}}
      choose(0,r);
    }
   }
  }
  for(const p of forced.reverse())sub(p);
 }
 rec();return {k,count:best.length,best:best.sort((a,b)=>a-b),nodes,rootlb};
}
const {bad,good}=run(), G=new Map(good);
const R=bad.map(([x,w,f])=>{
 const S=new Set();let z=x;for(const h of w){z+=2*h;S.add(z);}
 let y=x,a=[];for(const h of G.get(x)){y+=2*h;if(!S.has(y))a.push(-y);}
 return [...f,...a];
});
if(R.length!==174||Math.min(...R.map(a=>a.length))!==3)throw Error("lists");
const ans=[1,2,3].map(k=>multi(R,k));
if(String(ans.map(x=>x.count))!=="5,14,25")throw Error("optima");
const cut=multi(R.map(a=>a.filter(p=>p<0||p<=229)),2);
if(cut.count!==14||Math.max(...cut.best)!==229||ans[2].best.filter(x=>x<0).length!==4||Math.max(...ans[2].best)!==6521833)throw Error("tradeoff");
console.log({ans,cut});
```

The [prime-only robust panel](https://github.com/eliottcassidy2000/math/blob/efa553a7bfc8ae24164371cb82aa06cd7a12ec39/research/euler-gilbreath-period-four-one-lost-test-optimal-panel.md) rejects through arithmetic divisibility only. An anchor tests the other half of consecutiveness: absence of a known genuine prime. The same endpoint ledger gives both kinds of witness, but they cannot be counted as if they were the same test.
