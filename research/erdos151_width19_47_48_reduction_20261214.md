# Nineteen support sites: a 47-edge witness and an upper bound of 48

The extremal size of a triangle-free, K₂,₃-free graph on 19 vertices lies in **[47,48]**. This uses the [18-site ceiling of 44](https://github.com/eliottcassidy2000/math/commit/69b390adc3722cd1ceef813c0cc646095a6f61c2). The 47-edge witness has eighteen degree-five vertices and one degree-four vertex. It is verified directly below, irrespective of how it was found.

If a 19-site graph has at least 50 edges, deletion of any vertex shows its minimum degree is at least six. But d+Σ_{u~v}deg(u) ≤ 36 at every vertex, forcing every degree to be at most 5 when the minimum is 6. If there are exactly 49 edges, the minimum degree is at least five and the same inequality shows all degrees are at most six. There must be three degree-six vertices and sixteen degree-five vertices. In particular any degree-six vertex has only degree-five neighbors. Root at one of the degree-six vertices. All twelve shell sites carry two contacts: the degree-five parents contribute 24 incidences, the maximum possible. The labels are distinct and use every symbol exactly four times. Their three missing pairs must therefore be a perfect matching among the six parent symbols. This is one rooted label shape. Test which two of the twelve shell sites have degree six; the remaining ten have degree five. A full shell would need 19 internal edges. The exact search rejects all 66 placements in 286 recursive states.

Here codegree constraints are the named obstruction, not just a total ledger. This closes 49 but does not rule out a 48-edge chart. Nor does it realize any of these charts in an ambient marked host.

```js
const r=(function(){const L=[...Array(64).keys()].filter(i=>i.toString(2).replaceAll("0","").length===2 && ![3,12,48].includes(i));
function check(L,low){
 const A=new Uint32Array(19);
 const add=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;};
 for(let i=1;i<=6;i++)add(0,i);
 for(let j=0;j<L.length;j++)for(let i=0;i<6;i++)if(L[j]>>i&1)add(i+1,j+7);
 const pc=m=>{let k=0;for(;m;m&=m-1)k++;return k;};
 const need=L.map((_,i)=>((low>>i&1)?6:5)-pc(A[i+7]));
 let calls=0,hits=0,solution;
 function go(left){
  calls++;
  if(!left){hits++;solution=Array.from(A);return;}
  let i=-1, cand0, mn=99;
  for(let k=0;k<12;k++)if((left>>k&1)&&need[k]){
   let cand=[];
   for(let j=0;j<12;j++)if(j!==k&&(left>>j&1)&&need[j]&&!(A[k+7]>>>(j+7)&1)&&!(L[k]&L[j])){
    const u=k+7,v=j+7;
    if(A[u]&A[v])continue;
    let ok=true;
    for(let t=0;t<19;t++)if(((A[u]>>t&1)&&pc(A[t]&A[v])>=2)||((A[v]>>t&1)&&pc(A[t]&A[u])>=2)){ok=false;break;}
    if(ok)cand.push(j);
   }
   if(cand.length<need[k])return;
   if(cand.length-need[k]<mn){i=k;cand0=cand;mn=cand.length-need[k];}
  }
  if(i<0){hits++;solution=Array.from(A);return;}
  const req=need[i];const u=i+7;
  function pick(q,k){
   if(hits)return;
   if(!k){need[i]=0;go(left^(1<<i));need[i]=req;return;}
   for(let c=q;c<=cand0.length-k;c++){
    const j=cand0[c],v=j+7;
    if(!need[j]||(A[u]&A[v]))continue;let ok=true;
    for(let t=0;t<19;t++)if(((A[u]>>t&1)&&pc(A[t]&A[v])>=2)||((A[v]>>t&1)&&pc(A[t]&A[u])>=2)){ok=false;break;}
    if(!ok)continue;
    add(u,v);need[j]--;pick(c+1,k-1);need[j]++;add(u,v);
   }
  }
  pick(0,req);
 }
 go((1<<12)-1);
 return {calls,hits,solution};
}

let calls=0,hit;for(let i=0;i<12&&!hit;i++)for(let j=i+1;j<12&&!hit;j++){const r=check(L,1<<i|1<<j);calls+=r.calls;if(r.hits)hit={i,j,solution:r.solution};}
return {L,calls,hit};})();
if(r.hit||r.calls!==286)throw Error("49-edge test");
const A=[62,35137,70273,9409,18177,30721,278538,49420,327826,272404,71704,132642,295972,98856,131312,143490,140548,378880,136000];
function pc(m){let n=0;for(;m;m&=m-1)n++;return n;}
if(A.length!==19||A.reduce((a,b)=>a+pc(b),0)!==94)throw Error("size");
if(A.map(pc).sort().join()!==[4,...Array(18).fill(5)].join())throw Error("degrees");
for(let i=0;i<19;i++){
 if(A[i]>>i&1)throw Error("loop");
 for(let j=0;j<i;j++){
  const a=A[i]>>j&1,b=A[j]>>i&1,c=pc(A[i]&A[j]);
  if(a!==b||(a&&c)||c>2)throw Error("invalid witness");
 }
}
console.log(r.calls);
```
