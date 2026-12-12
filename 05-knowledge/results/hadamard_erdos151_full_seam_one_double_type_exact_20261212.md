# Exact cost of a full seam with one permitted doubled diagonal
2026-12-12 · hadamard

In K_(m,m,m), freeze its diagonal triangles, and require each ambient triangle to have both colors. Suppose the diagonal types X,Y,Z have only AB, AC, BC red, respectively, and D has AB and AC red. Write a,b,c,d for their populations and m=a+b+c+d. The exact minimum red total is

    m² + d + min(ac, bc, ab+ad, ab+bd).

To obtain the number of added reds subtract m+d. Permuting the parts handles another fixed doubled type. This extends the [all-single formula](hadamard_erdos151_full_seam_exact_mixed_defect_20261212.md).

**Upper bound.** Treat all D temporarily as X, or all as Y, and use the explicit minimum construction from the all-single formula. In that construction, a two-red triangle has its blue edge joining two distinct layers of the charged types. Adding back a diagonal red edge therefore never gives it a third red. The added edges are vertex-disjoint across layers, so no triangle gets two restorations. The two choices give respective excesses beyond m²+d of min((a+d)b,(a+d)c,bc) and min(a(b+d),ac,(b+d)c), whose minimum is the formula.

**Lower bound.** For every pair of layers let e be the off-diagonal red count minus two. Every e≥0 in this four-type model (two-layer check below), and the total red count is m²+d+Σe. If all populations are positive, sample one layer of each type independently and uniformly. On this quartet price the six charges with the products of their class sizes: ab·e(X,Y), ac·e(X,Z), and so on. Averaging gives exactly the total charge between distinct type classes. Each quartet reaches the claimed minimum:
- A positive charge on XZ or YZ costs at least ac or bc.
- Otherwise XY must be charged, by the all-single triple obstruction on X,Y,Z. If XD or YD also pays, the price is at least ab+ad or ab+bd.
- If none of those four contact pairs pays, the four-layer check forces e(X,Y)=3 and e(Z,D)=2. The price 3ab+2cd cannot improve the formula. If c≥min(a,b), it is at least ab+d min(a,b); otherwise it is at least c min(a,b).

When d=0 use the all-single result. When at least one of a,b,c is zero the claimed excess is zero and follows from the pair count. Thus the local test controls the absolute price at every layer count.

## Standalone local replay

Diagonal bit masks 1,2,4 mean AB,AC,BC and 3 is the double. The four-layer search propagates exact pair budgets and triangle lower/upper bounds, then branches without a cap.

```js
function check(D,charged){
const m=D.length, E=[], T=[], P=[];for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let i=0;i<m;i++)for(let j=0;j<m;j++)E.push([p,q,i,j]);const key=(p,q,i,j)=>E.findIndex(z=>z.join()===[p,q,i,j].join());
for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)T.push([key(0,1,a,b),key(0,2,a,c),key(1,2,b,c)]);
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)P.push([2+charged.filter(([a,b])=>a===i&&b===j).length,E.flatMap(([p,q,a,b],k)=>a===i&&b===j||a===j&&b===i?[k]:[])]);
const Q=[...T.map(t=>[1,2,t]),...P.map(([v,t])=>[v,v,t])];let V=E.map(([p,q,i,j])=>i!==j?-1:(D[i]>>(p+q-1)&1));let nodes=0;
function solve(V){nodes++;let again=true;while(again){again=false;for(let [l,u,s] of Q){let r=0,t=[];for(let j of s)if(V[j]===1)r++;else if(V[j]<0)t.push(j);if(r>u||r+t.length<l)return null;if(t.length&&(r===u||r+t.length===l)){for(let j of t)V[j]=+(r!==u);again=true;}}}
 let i=V.indexOf(-1);if(i<0)return V;let Y=V.slice();Y[i]=0;let a=solve(Y);if(a)return a;V[i]=1;return solve(V);}
const v=solve(V);return {ok:!!v,nodes,out:v?E.filter((_,i)=>v[i]):null};}
const U=[1,2,4,3];
function twoLayer(i,j,r){
 const bits=(t,k)=>t>>k&1;
 for(let x=0;x<64;x++){
  if(x.toString(2).replaceAll("0","").length!==r)continue;
  const col=(p,u,v)=>u===v?bits(u?j:i,p):bits(x,2*p+u);
  let ok=true;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
   const w=col(0,a,b)+col(1,a,c)+col(2,b,c);
   if(w===0||w===3)ok=false;
  }
  if(ok)return true;
 }
 return false;
}
for(const i of U)for(const j of U)for(const r of [0,1])
 if(twoLayer(i,j,r))throw Error("off-diagonal cost below two");
const feasible=[];
for(let x=0;x<=4;x++)for(let z=0;z<=4;z++)
 if(check([1,2,4,3],[...Array(x).fill([0,1]),...Array(z).fill([2,3])]).ok)
  feasible.push([x,z]);
if(JSON.stringify(feasible)!=="[[3,2]]")throw Error(JSON.stringify(feasible));
```
