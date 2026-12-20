# The separated two-window parity budget is exact at every distance

Let B(d) be the fewest fixed pools, with rereads allowed, that separate the actual four-toggle word from each lower-weight alternative by at least d reports. The two raw windows may not be mixed within a pool. [Neményi's 19-for-8 block and dual witness](https://github.com/eliottcassidy2000/math/blob/a72cd02a90cde43ca577476a4d472a35fa918d1a/research/nemenyi-gilbreath-separated-pascal-nineteen-for-eight.md) gave exact bounds in five residues and a one-pool gap in residues 1, 2, 5. Those three remaining residues all pay the extra pool, at every scale:
```
B(8k+r) = 19k + [0,4,6,8,10,13,15,17][r].
```
Via the [adaptive reread theorem](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md), exact adaptive cost is consequently B(t+1)+t+e for all t lies and e erasures in these windows. This is the finite local parity diagnostic, not a new prime-gap certificate.

## Why testing three finite residue problems covers arbitrarily large distances

The weighted witness has weight 19, and each pool sees weighted mass ≤8. At the attempted lower bound n=ceil(19d/8), the budget 8n−19d equals the sum of two nonnegative integer quantities: the weight deficits of all used pools, and the weighted cover surplus at the nine witnesses. For d≡1,2,5 mod8, that budget is respectively 5,2,1. This leaves just 93,10,2 possible combinations of deficient-class multiplicities and witness surpluses.

Group the thirty physical masks by their identical incidence on the nine witnesses. Eleven types are saturated, and four deficient. Let v be the eleven saturated type counts. In the group order of the replay, the positive vector z=(1,1,1,1,2,1,2,1,2,5,2) has total 19 and gives exactly eight incidences to each witness. For every bad signature, optimistically credit each type with a hit if *either* of its physical masks hits it. Of the 93 bad signatures, 17 then receive exactly eight hits from z. Retain just those constraints.

If a solution existed at d=8k+r, subtract k z from the saturated counts, keeping deficient counts unchanged. The adjusted integers **need not be nonnegative**. The nine exact witness equalities become the residue-r equalities, and all 17 retained relaxed inequalities become residue-r inequalities. Thus excluding even signed integer solutions in this smaller problem suffices; no subtraction of a physical bank is assumed.

The nine witness rows on the eleven saturated counts have rank nine. Their solutions are given by a right inverse and two free integer counts (indices 8 and 10 in zero-based class order). In each slack case the 17 inequalities give finite bounds on both variables, successively. The whole check is exact small-integer arithmetic after multiplying the parametrization by eight. It leaves zero possibilities in all three residues. The already published block and residual banks attain the other side.

```js
const w=x=>x?1+w(x&(x-1)):0,g=2062;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=0;j<=i;j++)if((i&j)===j&&(x>>j&1))y^=1<<i;return y;};
const d=[...new Set(Array.from({length:4096},(_,x)=>x).filter(x=>w(x)<=3).map(x=>P(x^g)&3855))].sort((a,b)=>a-b);
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(x=>[x,x<<8]);

const W=[[2,2],[3078,2],[4,2],[1036,2],[8,2],[522,1],[2570,1],[14,2],[2048,5]];
const weight=q=>W.reduce((s,[x,v])=>s+v*(w(q&x)&1),0);
if(d.length!==93||d.includes(0)||P(2048)!==2048||
 W.some(([x])=>!d.includes(x))||W.reduce((a,[x,v])=>a+v,0)!==19||
 Q.some(q=>weight(q)>8))throw Error("dual");

const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const group=[];
for(const q of Q){const row=W.map(([x])=>w(x&q)&1);let c=group.find(t=>t.row.join()===row.join());if(c)c.q.push(q);else group.push({row,q:[q],wt:weight(q)});}
const U=group.filter(x=>x.wt===8),G=group.filter(x=>x.wt<8),PIV=[0,1,2,3,4,5,6,7,9],F=[[4,4],[0,0],[-4,-4],[-4,-4],[-8,0],[0,0],[0,-8],[4,4],[8,0],[0,0],[0,8]],R=[[2,2,-2,-2,-2,1,1,2,-3],[-2,2,2,2,-2,-1,-1,2,-1],[2,-2,2,2,-2,1,1,-2,1],[-2,-2,-2,2,2,1,1,2,1],[0,0,0,0,0,-4,4,0,4],[2,2,-2,2,2,-1,-1,-2,-1],[0,0,0,0,0,4,-4,0,4],[-2,2,2,-2,2,1,1,-2,-3],[2,-2,2,-2,2,-1,-1,2,3]],H=U.map((_,i)=>PIV.includes(i)?R[PIV.indexOf(i)]:Array(9).fill(0));
const step=[1,1,1,1,2,1,2,1,2,5,2];
for(let i=0;i<9;i++){const row=U.map(x=>x.row[i]);if(dot(row,step)!==8)throw Error("step");for(let j=0;j<9;j++)if(H.reduce((s,x,k)=>s+row[k]*x[j],0)!==(i===j?8:0))throw Error("right inverse");for(let j=0;j<2;j++)if(F.reduce((s,x,k)=>s+row[k]*x[j],0)!==0)throw Error("kernel");}
if(F[8].join()!=="8,0"||F[10].join()!=="0,8"||step.reduce((a,b)=>a+b)!==19)throw Error("normalization");
function row(x,C){return C.map(c=>Math.max(...c.q.map(q=>w(x&q)&1)));}
const constraints=d.map(x=>[row(x,U),row(x,G)]).filter(([u])=>dot(u,step)===8);
if(constraints.length!==17)throw Error("persistent constraints");
function check(r){
 let count=0,fit=0;
 function test(g,E){count++;
   const b=E.map((x,i)=>x+r-G.reduce((s,a,k)=>s+a.row[i]*g[k],0)),L=H.map(h=>dot(h,b));
   const C=constraints.map(([u,v])=>[F.reduce((s,f,i)=>s+u[i]*f[0],0),F.reduce((s,f,i)=>s+u[i]*f[1],0),dot(u,L)+8*dot(v,g)-8*r]);
   const low=Math.ceil(Math.max(...C.filter(([a,b])=>a>0&&!b).map(([a,b,c])=>-c/a)));
   const high=Math.floor(Math.min(...C.filter(([a,b])=>a<0&&!b).map(([a,b,c])=>-c/a)));
   if(!Number.isFinite(low)||!Number.isFinite(high))throw Error("x bound");
   for(let x=low;x<=high;x++){
     const lo=Math.ceil(Math.max(...C.filter(([a,b])=>b>0).map(([a,b,c])=>(-c-a*x)/b)));
     const hi=Math.floor(Math.min(...C.filter(([a,b])=>b<0).map(([a,b,c])=>(-c-a*x)/b)));
     if(!Number.isFinite(lo)||!Number.isFinite(hi))throw Error("y bound");
     for(let y=lo;y<=hi;y++)if(C.every(([a,b,c])=>a*x+b*y+c>=0)&&F.every(([a,b],i)=>(L[i]+a*x+b*y)%8===0))fit++;
   }
 }
 function surplus(g,E,s){const i=E.length;if(i===9){if(!s)test(g,E);return;}const wt=W[i][1];for(let x=0;x*wt<=s;x++)surplus(g,E.concat(x),s-x*wt);}
 function deficits(g,s){const i=g.length;if(i===G.length){surplus(g,[],s);return;}const wt=8-G[i].wt;for(let x=0;x*wt<=s;x++)deficits(g.concat(x),s-x*wt);}
 deficits([],8*Math.ceil(19*r/8)-19*r);return [count,fit];
}
const out=[1,2,5].map(check);
if(JSON.stringify(out)!=="[[93,0],[10,0],[2,0]]")throw Error(JSON.stringify(out));

```
