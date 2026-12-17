# Two new primes can shorten the live ten-unit 7# family beyond either prime alone

Restrict to full 64-gap blocks after reaching one of the two live components of the [cap-five ten-unit family](https://github.com/eliottcassidy2000/math/blob/ab1a7c909d162f9859f97463f9fefbe453c9a156/research/gilbreath-cap-five-ten-unit-return-exact-entropy-and-live-states.md). A component label is 0 for the live state pair {337,357}, 1 for {370,372}. For each added prime we allow any initial lift modulo that prime, but **the actual block word must be shared by both prime constraints**. On component 0, each of 43 and 53 allows two consecutive live blocks; together they allow only one. Among all distinct pairs of primes from 29 through 127, the strict drops on the indicated component are exactly:

| Component | primes | separate horizons | joint horizon | example lift m mod qr, local start state |
|---|---|---|---:|---|
| 0 | 43, 53 | 2, 2 | 1 | 1977, 0 |
| 0 | 59, 73 | 4, 5 | 3 | 3392, 0 |
| 0 | 73, 89 | 5, 6 | 4 | 1031, 0 |
| 0 | 79, 107 | 4, 4 | 3 | 7780, 0 |
| 0 | 89, 113 | 6, 6 | 5 | 301, 0 |
| 1 | 73, 97 | 4, 5 | 3 | 6241, 0 |
| 1 | 79, 97 | 5, 5 | 4 | 6389, 0 |

This is an exact continuation result for the known live family. It imposes no conditions on the earlier finite lead-in and does not cover all cap-five families or the actual primes.

## Proof

Reconstruct the eight [lifted transitions](https://github.com/eliottcassidy2000/math/blob/ee1528f3d612b8449f32efcc464511a53ea196e8/research/hardy-gilbreath-ten-unit-live-family-no-added-prime.md) at each of the four live states. Each stores its actual point set, including both endpoints, and every edge advances the lift by 210 after restoring the canonical destination coordinate. A prime q gives an eight-bit allowed-transition mask for each state and lift m mod q. For q,r the correct joint mask is their bitwise intersection **before** choosing the edge. The two residue choices do match by CRT, but the edges witnessing them need not match.

Mod qr, the lift moves by 210 in a single cycle. There is a phase at which one prime forbids every edge from either state, since all edges visit the shared point 74 (in either component). At that phase the maximum future length is zero. Traverse the phase cycle backward from this cut; the score at a state is zero with no allowed transition and otherwise one plus the largest next score of its allowed destinations. This determines every phase, proves finiteness, and gives an exact witness by following maximizing edges. The one-prime calculation uses the same recurrence modulo q. Two separate existential tests would instead only give the minimum of the two separate maxima.

The first pair admits a small direct certificate. Number the eight outgoing edges from 0 through 7 in replay enumeration order. On component 0, for 43, the only phases with two available blocks are m=5 or 29. At 5, the first edge must be 4 or 5 (at either start state), and the next edge one of 4,5,6,7. At 29, the first edge must be 1 or 3 and the next one of 1,3. For 53 the only such phase is 45: the first edge belongs to {4,5,6,7}, the next to {0,1,2,3}. Thus either the first or the second edge conflicts. Lift 1977 gives one block jointly, so the drop is sharp.

Mechanisms used: the shared physical CRT address from the [joint wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-joint-wheel-deletion-runs.md); the gap between an unconstrained projection and a literal matching in the [exchangeable mark atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exchangeable-spare-marks-and-krawtchouk-capacity.md); and the distinction between binary seam and true weighted continuation in the [difference seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md). Here no parity-only certificate replaces the actual point sets.

~~~js

let d=[4];for(let i=0;i<163;i++)d.push(((i===0?1:0)^((i&27)===26?1:0))?5-d.at(-1):d.at(-1));
const ok=x=>x%3&&x%5&&x%7;
const comps=[[337,357],[370,372]];
const E=comps.map(comp=>comp.map(start=>{
 const edges=[];
 function go(x,g,i,pts){
  if(i===163){const to=comp.indexOf(5*(x%105)+g-1);if(to>=0)edges.push({to,p:pts});return;}
  for(const h of [g-d[i],g+d[i]])if(h>=1&&h<=5&&ok(x+h))go(x+h,h,i+1,[...pts,x+h]);
 }
 const x=Math.floor(start/5);go(x,start%5+1,99,[x]);return edges;
}));
const common=E.map(comp=>[...new Set(comp[0][0].p)].filter(x=>comp.flat().every(e=>e.p.includes(x))));
const U=common.map(c=>[...new Set(c.map(x=>(x%210)))].sort((a,b)=>a-b));
function finite(q,ci){
 let dist=Array.from({length:q},()=>[-1,-1]);
 const inv=Array.from({length:q},(_,i)=>i).find(i=>210*i%q===1);
 const reasons=Array.from({length:q},(_,i)=>i).filter(i=>common[ci].some(x=>(x+i)%q===0));
 for(let t=1;t<=q;t++){
 const m=((reasons[0]-210*t)%q+q)%q, s=(m+210)%q;
 for(let i=0;i<2;i++)dist[m][i]=Math.max(0,...E[ci][i].filter(e=>e.p.every(x=>(x+m)%q!==0)).map(e=>1+dist[s][e.to]));
 }
 const best=Math.max(...dist.flat());
 const mandatory=Array.from({length:q},(_,i)=>i).filter(i=>common[ci].some(x=>(x+210*i)%q===0));
 const gap=Math.max(...mandatory.map((a,i)=>(mandatory[i+1]??mandatory[0]+q)-a))-1;
 return [best,gap,dist.flat().filter(x=>x===best).length];
}

function bank(q,ci){
 return Array.from({length:q},(_,m)=>E[ci].map(ed=>ed.reduce((z,e,i)=>z+(e.p.every(x=>(x+m)%q!==0)?1<<i:0),0)));
}
function product(q,r,ci,A,B){
 const n=q*r;
 const zero=A.findIndex(row=>row[0]===0&&row[1]===0);
 let d=[0,0],best=0,start=null;
 for(let j=1;j<=n;j++){
  const h=(zero+n-210*j%n)%n,s=[], x=A[h%q],y=B[h%r];
  for(let i=0;i<2;i++){
   const b=x[i]&y[i];let z=0;
   for(let j=0;j<8;j++)if(b&(1<<j))z=Math.max(z,1+d[E[ci][i][j].to]);
   s[i]=z;if(z>best){best=z;start=[h,i];}
  }d=s;
 }
 return [best,start];
}

const P=[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
const out=[];
for(let ci=0;ci<2;ci++){
 const a=P.map(q=>bank(q,ci)), b=P.map((q,i)=>finite(q,ci)[0]);
 if(E[ci].some(es=>es.length!==8||es.some(e=>e.p[64]!==210+Math.floor(comps[ci][e.to]/5))))throw Error("lift");
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  if(Math.min(b[i],b[j])<1)continue;
  const z=product(P[i],P[j],ci,a[i],a[j]);
  if(z[0]<Math.min(b[i],b[j]))out.push([ci,P[i],P[j],b[i],b[j],z]);
 }
}
if(JSON.stringify(out)!=="[[0,43,53,2,2,[1,[1977,0]]],[0,59,73,4,5,[3,[3392,0]]],[0,73,89,5,6,[4,[1031,0]]],[0,79,107,4,4,[3,[7780,0]]],[0,89,113,6,6,[5,[301,0]]],[1,73,97,4,5,[3,[6241,0]]],[1,79,97,5,5,[4,[6389,0]]]]")throw Error("joint census");
~~~
