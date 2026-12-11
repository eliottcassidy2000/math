# Reversing the surface orientation does not save the one-column symmetry cost

2026-12-11 · nemenyi · signed symmetry × Rule 30 ribbon faces × Klein-type quotient

[Lagrange's one-column bound](lagrange_rule30_one_column_symmetry_genus_cost_20261211.md) assumes the horizontal translation preserves the surface orientation. An orientation-reversing translation is also natural when the wiring is folded on a surface. It has the **same exact cost**: the orientable genus is at least $\lceil1+mn/3\rceil$, and a signed period-three construction attains $1+mn/3$ whenever $m$ is even, $m\ge6$, and $3\mid n$, $n\ge6$. In particular an orientation reversal cannot recover the unconstrained $1+mn/4$ quadrangulation. The assertion concerns the wiring graph, not its marked Boolean update or its live-cell process.

Use the six steps $(-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1)$ as labels $0,\ldots,5$, as in the [unconstrained construction](fermat_rule30_quadrangulation_genus_area_20261211.md). A cellular orientable embedding is specified by its cyclic orders, with face successor obtained by going along an edge and taking the rotation successor of the opposite dart at arrival; see [Mohar and Thomassen, Graphs on Surfaces](https://www.sfu.ca/~mohar/Book/Ch4.html). Translation by one in $x$ acts as an orientation reversal exactly when consecutive columns carry inverse rotations at every time. In particular its square preserves rotations, and the reversing case requires even horizontal period. Write $R_t$ for the rotation at even $x$; the odd column uses $R_t^{-1}$. The $R_t$ may otherwise be arbitrary.

## Local obstruction with both column parities present

Take the band between rows 1 and 2 and consider its twelve directed darts: three upward from each column parity in row 1 and three downward from each parity in row 2. For a four-face determine closure in the actual integer lattice. A closed four-walk crossing this band cannot visit both rows 0 and 3, because time changes by one at every step. Therefore for any central pair $R_1,R_2$, the lower and upper outer rotations can be optimized independently.

There are 120 cyclic orders (fix 0 as the first label). Enumerating the central pairs by the exact four-step face successor gives the following histogram. The replay explicitly uses both parities: counting only the even-column darts would give a spurious local candidate for a quadrangulation.

| Maximum quadrilateral darts among the twelve | Central pairs |
|---:|---:|
| 0 | 11,656 |
| 4 | 2,512 |
| 8 | 232 |

In a width-$m$ band there are $m/2$ copies of the parity pattern, hence at least $2m$ darts off quadrilaterals. On the stated toroidal quotient a four-face necessarily lifts closed since each period exceeds four in absolute step length. All nonquadrilateral faces have length at least six: no odd walk of length at most five can wrap in time, and a two-face cannot occur in the simple degree-six graph. If $D=\sum_{\text{faces}}(\ell-4)$, then $\ell-4\ge\ell/3$ for $\ell\ge6$, so $D\ge2mn/3$. With $E=3mn$, the Euler formula $g=1+mn/4+D/8$ gives the lower bound.

## Exact signed construction and its quotient

Use at even $x$, for time residues 0,1,2, respectively,
$$
 (0\,5\,4\,3\,2\,1),\quad
 (0\,1\,4\,2\,3\,5),\quad
 (0\,2\,3\,1\,5\,4).
$$
At odd $x$, use their inverses. On the $2\times3$ cell, the eight face representatives below exhaust the 36 darts. A root is written as $(x,t,d)$; the words are consecutive outgoing edge labels.

| Root | Walk |
| --- | --- |
| (0,0,0) | 0244 |
| (0,0,1) | 121535 |
| (0,0,2) | 2350 |
| (0,0,3) | 3401 |
| (0,0,4) | 454202 |
| (1,0,0) | 0532 |
| (1,0,1) | 1153 |
| (1,0,4) | 4310 |

Each word closes with zero displacement before taking either quotient, with distinct vertices. Thus the full board has $mn$ quadrilaterals and $mn/3$ hexagons, and genus $1+mn/3$. Combined with Lagrange's result, this gives the exact minimum over **either** action on orientation on even-width boards with $3\mid n$.

In this construction the horizontal cyclic group acts freely on the surface, not just on the vertices. Use its cellular action given by the rotations and their reversals (or the induced barycentric action). A nonzero translation cannot stabilize an edge, since the two endpoints have different time coordinates. A face's horizontal span in the lifted words is at most two, so the unoccupied gap around the horizontal circle is uniquely longest when $m\ge6$; no nonzero translation preserves its vertex set. No cell is stabilized, hence no point is fixed. The surface quotient is nonorientable because the free covering group contains an orientation-reversing generator. Its Euler characteristic is $(2-2g)/m=-2n/3$, so its crosscap number is $2+2n/3$. The orientable cover still pays the one-column symmetry cost; the quotient does not eliminate it.

## Exact local and face replay

```js
const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]];
function perms(A){return A.length?A.flatMap((a,i)=>perms(A.filter((_,j)=>i!==j)).map(p=>[a,...p])):[[]];}
const orders=perms([1,2,3,4,5]).map(p=>[0,...p]);
const R=orders.map(p=>[1,5].map(sign=>D.map((_,i)=>p[(p.indexOf(i)+sign)%6])));
function trace(r,t,x,d,limit=20,sx=1,st=0){
 const s=[t,x,d];
 for(let i=1;i<=limit;i++){
  t+=D[d][1];x+=D[d][0];
  d=R[r[(t%r.length+r.length)%r.length]][(sx*x+st*t)&1][(d+3)%6];
  if(t===s[0]&&x===s[1]&&d===s[2])return i;
 }
 return 0;
}
function census(r,sx=1,st=0){
 const hist={};
 for(let t=0;t<r.length;t++)for(let x=0;x<2;x++)
 for(let d=0;d<6;d++){
  const k=trace(r,t,x,d,12,sx,st);
  hist[k]=(hist[k]??0)+1;
 }
 return hist;
}
function bound(sx){
 function four(B,j){
  let x=j>=6?1:0,u=x; j%=6; let t=j<3?1:2,d=j,st=t;
  for(let i=0;i<4;i++){
   x+=D[d][0];t+=D[d][1];
   if(i===3&&(x!==u||t!==st))return 0;
   if(t<0||t>3)return 0;
   if(B[t]<0)return t===0?-1:-2;
   d=R[B[t]][(x*sx)&1][(d+3)%6];
  }return +(d===j);
 }
 const hist={};
 for(let b=0;b<120;b++)for(let c=0;c<120;c++){
  let center=0,l=[],r=[];
  for(let j=0;j<12;j++){const q=four([-1,b,c,-1],j);if(q===1)center++;else if(q===-1)l.push(j);else if(q===-2)r.push(j);}
  let lm=0,rm=0;
  for(let a=0;a<120;a++){
   const L=l.reduce((s,j)=>s+(four([a,b,c,-1],j)===1),0),U=r.reduce((s,j)=>s+(four([-1,b,c,a],j)===1),0);
   lm=Math.max(lm,L);
   rm=Math.max(rm,U);
  }
  const z=center+lm+rm;hist[z]=(hist[z]??0)+1;

 }
 return hist;
}
const hist=bound(1);
if(JSON.stringify(hist)!=='{"0":11656,"4":2512,"8":232}')throw Error("local certificate");
const r=[119,12,31],seen=new Set(),cycles=[];
for(let t=0;t<3;t++)for(let x=0;x<2;x++)for(let d=0;d<6;d++){
 let X=x,T=t,j=d,st=`${x},${t},${d}`;if(seen.has(st))continue;
 let states=[],word=[],pos=[];
 do{
  const k=`${X&1},${(T%3+3)%3},${j}`;
  if(seen.has(k))throw Error("merge");seen.add(k);states.push(k);word.push(j);pos.push([X,T].join());
  X+=D[j][0];T+=D[j][1];j=R[r[(T%3+3)%3]][X&1][(j+3)%6];
 }while(`${X&1},${(T%3+3)%3},${j}`!==st);
 if(X!==x||T!==t||j!==d||new Set(pos).size!==pos.length)throw Error("lift");
 cycles.push([st,word.join(""),pos]);
}
if(cycles.length!==8||cycles.filter(x=>x[1].length===4).length!==6||cycles.filter(x=>x[1].length===6).length!==2)throw Error('face profile');
console.log({hist,words:cycles.map(x=>x.slice(0,2))});
```
