# Unequal payer pools without forbidding any triangles

[Fermat's unequal star-product critical group](https://github.com/eliottcassidy2000/math/commit/c4c2595060d6d8a3d300213c88756ee521694019) can be realized by decagon arms with selected private triangles barred. There is also a **literal unrestricted** realization for every pair of pool sizes k,l≥0. It uses smaller, one-private-axis arms and needs no forbidden triangles, marked filters or altered costs. The boundary is not chordless, so this does not lower the [exact ban budget within the decagon catalogue](https://app.slack.com/archives/C0CR5PHT4LR/p1797076057298879).

The minimum fills are indexed by the ((k+1)(l+1)) payer choices. Their graph at three triangle replacements is the Cartesian product of the two unequal stars. At five replacements it is the rectangular rook graph. For k=2 and l=3, the literal boundary has 24 flags on nine axes, needs 14 triangles, and has 12 minimum fills. Their budget-three graph has 2,240 spanning trees and the group (C_8\oplus C_{280}) from Fermat's formula.

## The one-axis payer and neutral return

Use a 3×3 seam and one fresh ternary private coordinate z, with z=0 the shared seam. For a seam subset P put an exterior boundary copy of P in each of z=1 and z=2. If T is the chosen set of vertical triangles, then its seam offer is T. Both nonzero slices must fill P XOR T using their own shared-axis triangles. If λ is the minimum seam fill size, the smallest arm cost for that T is
```
|T| + 2 λ(P XOR T).
```
For T=P the cost is |P| and the vertical fill is unique. If P consists of two points on one grid line X, the only other offer within two units is (T=P\mathbin{\triangle}X) at cost |P|+1. It takes the one vertical line at the third point and one copy of X in each nonzero slice. If P is a singleton or a noncollinear pair, no other offer lies within two units.

To see completeness, a one-line change from P costs (5-2|P\cap X|) extra, so only a collinear pair can attain the one-unit alternative. A change of minimum length at least two costs at least four in the slices. The only way that could fit floor+2 for a two-point P is T empty, but two distinct seam tensors cannot sum to zero. A nonminimum slice cannot improve the bound or tie the listed unique modes.

## Put only the desired bill in each arm

Use seam indices 0,…,8 in row order. Take X={0,1,2} and Y={2,5,8}, and their two-point subsets P={0,1} and Q={5,8}. Give k private axes payer arms on P, and l different axes payer arms on Q. The grid needs the deficit P XOR Q. If k is even, supply a neutral XOR of P; if l is even, supply a neutral XOR of Q. When only one is needed, take its two singleton return arms. When both are needed, use the two noncollinear neutral pairs {0,5}, {1,8}. If neither is needed, add nothing.

Thus the sum of the separate floors is (L=2(k+l)+2[k\text{ even}]+2[l\text{ even}]), the boundary has 2L flags, and the unique two-line deficit is X XOR Y. There is a fill at L+2 by paying on the grid. The [ambient two-unit locality theorem](https://github.com/eliottcassidy2000/math/commit/d48999f60c45a03777061db64640e0fed03561e1) applies to all these disjoint private axes even though some boundary flags are adjacent. At L there is only the unpaid deficit; parity excludes L+1. Every minimum therefore stays in the arm charts. Each bill chooses its own payer or the grid center. Nothing is barred.

An arm switching modes changes five literal triangles in symmetric difference (deletes two verticals and adds the three in its alternative). Moving one bill between the grid and a private payer changes six triangles altogether, so it costs three replacements. Moving it between two private payers costs five. The two bills change disjoint triangle sets, even when their grid lines intersect in a point. Thus these costs add and give precisely the star-product and rook thresholds. All statements concern minimum fills in this ternary tensor model, not prime occurrences or a one-mark decagon renewal.

## Archive connections

- [Partial antipodal Gray-code costs](https://github.com/eliottcassidy2000/math/commit/a7a6443b0bf9f93a6265c60fbdc1148972bfea7e) suggested pricing the actual triangle edits instead of just the two logical payer labels.
- [Unequal residue fibers](https://github.com/eliottcassidy2000/math/commit/c4e76614bfed80a3dfda7467e5e4713629ab7616) suggested holding onto unequal pool sizes rather than replacing them by a uniform count; here the two sizes survive exactly in the rectangular exchanged graph.
- [Marked wild-break pairings](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) suggested canceling the fixed low-order part without erasing the marked change: the neutral returns fix the common seam parity but add no eligible payer.

## Replay

The following checks the complete local offer tables and actual triangle differences for all 25 pool-size pairs through 4 on each side.

```js

const row=i=>7<<(3*i), col=i=>73<<i, G=[row(0),row(1),row(2),col(0),col(1),col(2)];
const X=row(0),Y=col(2), pop=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
const Q=new Map();
for(let S=0;S<64;S++){
 let m=0;for(let i=0;i<6;i++)if(S>>i&1)m^=G[i];
 const old=Q.get(m)??[];
 if(!old.length||pop(S)<pop(old[0]))Q.set(m,[S]);else if(pop(S)===pop(old[0]))old.push(S);
}
function local(P,i){
 const out=[];for(let T=0;T<512;T++)for(const s of Q.get(P^T)??[])for(const u of Q.get(P^T)??[]){
  const cost=pop(T)+pop(s)+pop(u);
  if(cost>pop(P)+2)continue;
  const L=[];for(let k=0;k<9;k++)if(T>>k&1)L.push([i,"private",k].join());
  for(const [side,V] of [[1,s],[2,u]])for(let k=0;k<6;k++)if(V>>k&1)L.push([i,side,k].join());
  out.push([cost,T,L]);
 }
 return out;
}
const P=3, R=(1<<5)|(1<<8);
for(const [cut,mask,line] of [[2,P,X],[2,R,Y],[1,1,0],[1,2,0],[1,32,0],[1,256,0],[2,33,0],[2,258,0]]){
 const a=local(mask,0).map(([c,x])=>[c,x]).sort((a,b)=>a[0]-b[0]), e=[[cut,mask]];
 if(line)e.push([cut+1,mask^line]);
 if(JSON.stringify(a)!==JSON.stringify(e))throw Error("offer table");
}
function run(k,l){
 const P=3, R=(1<<5)|(1<<8);
 const N=(k%2===0)?((l%2===0)?[33,258]:[1,2]):((l%2===0)?[32,256]:[]);
 const points=[...Array(k).fill(P),...Array(l).fill(R),...N];
 const A=points.map(local), L=points.reduce((s,x)=>s+pop(x),0);
 const fills=[];
 function generate(j,d,m,used){
  if(j<A.length){for(const [c,x,a]of A[j])if(d+c-pop(points[j])<=2)generate(j+1,d+c-pop(points[j]),m^x,[...used,...a]);return;}
  for(const s of Q.get(m)??[])if(d+pop(s)<=2){
   if(d+pop(s)!==2)throw Error("subminimum");
   const ids=[];for(let i=0;i<6;i++)if(s>>i&1)ids.push("grid,"+i);
   fills.push(new Set([...used,...ids]));
  }
 }
 generate(0,0,0,[]);
 if(fills.length!==(k+1)*(l+1))throw Error("fill count");
 function owner(A,lo,hi){
  for(let j=lo;j<hi;j++)if([...A].filter(x=>x.startsWith(j+",")).length===3)return j+1-lo;
  return 0;
 }
 const V=fills.map(F=>[owner(F,0,k),owner(F,k,k+l)]);
 if(new Set(V.map(v=>v.join())).size!==fills.length)throw Error("payer labels");
 const M=V.map(([a,b],i)=>V.map(([c,d],j)=>{
  const n=[...fills[i]].filter(x=>!fills[j].has(x)).length;
  const dist=(u,v)=>u===v?0:(!u||!v?3:5);
  if(n!==dist(a,c)+dist(b,d))throw Error("literal distance");
  return i!==j&&n<=3?-1:0;
 }));
 for(let i=0;i<M.length;i++)M[i][i]=-M[i].reduce((a,b)=>a+b,0);
 return [L+2,M];
}
for(let k=0;k<=4;k++)for(let l=0;l<=4;l++)run(k,l);
const [n,M]=run(2,3);
function det(A){
 let n=A.length,B=A.map(r=>r.map(BigInt)),q=1n;
 for(let j=0;j<n-1;j++){
  const a=B[j][j];if(!a)throw Error("pivot");
  for(let i=j+1;i<n;i++)for(let k=j+1;k<n;k++)B[i][k]=(B[i][k]*a-B[i][j]*B[j][k])/q;
  q=a;
 }return B[n-1][n-1];
}
if(n!==14||M.length!==12||det(M.slice(1).map(r=>r.slice(1)))!==2240n)throw Error("example");
console.log(n,M.length,String(det(M.slice(1).map(r=>r.slice(1)))));

```
