# The first Paley graph and trace collision at eight-torsion

Over F_73, the ordered branch quartets (0,1,2,72) and (0,1,3,4) induce the same complete Paley graph, and both monic quartics have 64 rational points (trace 10). The rational groups are nevertheless **C₄×C₁₆** and **C₈×C₈**, respectively. This is the smallest field of order 1 mod 4 in which the marked graph and exact trace can agree but the rational 8-torsion groups differ. A two-by-two matrix of quadratic characters at **half-points**, rather than at branch points, exactly supplies the missing invariant when 4-torsion is full.

## The marked halving matrix

For Q=(a,b,c,d), set D=(d−a)(d−b)(d−c) and use the monic cubic model
    X=D/(x−d),   Y=D y/(x−d)²,   e_i=−D/(d−i),   i in {a,b,c}.
The transformation sends the branch point d to the identity and the other branch points to the nonzero 2-torsion. Write T_i=(e_i,0). For the full rational 4-torsion case identified by [Euler's opposite-edge products](https://github.com/eliottcassidy2000/math/commit/0f4fd123287b9d638ade302f7f75729ab91a50b9), all pair differences in the monic model are squares. Pick square roots r²=e_i−e_j, s²=e_i−e_k; a half P_i of T_i has X-coordinate e_i+rs. This is the specialization to T_i of the [Bekker–Zarhin halving formula and criterion](https://arxiv.org/abs/1702.02255). Its class modulo 2E(F_q) can be read by the three square-class bits of X(P_i)−e_j over all j. These values are nonzero, and their product is a square, so any two bits suffice.

Halves differing by E[2] have the same class modulo 2E because E[4] is rational. More explicitly, each coordinate pair for a root defines a quadratic character on E/2E: the function X−e_j has divisor 2(T_j)−2(O) and supplies the usual 2-descent map. Here one can avoid invoking the full map to determine the rank: the halved root classes form the subgroup 4E∩E[2]. The third half P_k agrees with P_i+P_j modulo E[2]. The square classes therefore give a two-by-two binary matrix from any two roots and any two coordinates. Its kernel consists exactly of those marked 2-torsion classes that admit a rational quarter. Consequently if its rank is r, the rational 8-torsion is C₈^(2−r)×C₄^r. Equivalently the three direct half-point tests identify every marked class with no matrix notation.

For the two examples the monic roots are (67,70,71) and (70,69,61); the three-bit rows for their chosen halves are, respectively,
    (110,110,000), (000,000,000).
The ranks are 1 and 0. The point count 64 then fixes the full groups, since the rank is exactly two and both invariant factors are divisible by four. The quartic counts need both points at infinity; the cubic replay counts one.

## Minimality over all odd prime powers with q≡1 mod 4

If rational 4-torsion has rank zero or one at the fourth layer (E[4]≅C₂² or C₂×C₄), its 8-torsion type is determined by the order of the group together with E[4]. In rank one, the smaller 2-primary factor is exactly 2, so this follows from the valuation of the order. If 4-torsion is full and 8-torsion differs at equal point counts, one of the groups must have full rational E[8]: once 64 divides the point count, at least one factor is≥8, and below that count divisibility threshold neither group can have two such factors. Below the threshold the order determines whether there are any, since having neither forces the 2-primary part to have order 16.

Full rational E[8] requires q≡1 mod 8 by the Weil pairing and #E≥64. Hasse's bound rules out q<49. Of the field orders in [49,73), only 49 is 1 modulo 8 (57 and 65 are not prime powers). At 49 equality in Hasse is necessary, with trace −14. If π is Frobenius, deg(π+[7])=49+7(−14)+49=0, so π=−[7]. Thus π−1=−[8] and every curve with this trace has full rational E[8], ruling out a collision. The F_73 example proves sharpness.

This extends the [Paley cross-ratio and pole chart](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) in a different direction from trace extension: even the *full base elliptic Frobenius polynomial* and every branch-edge sign need not determine the rational 8-torsion. The missing data is marked halving, not another moment of the trace. It is a finite elliptic chart, not an absolute shtuka construction.

## Replay

For 3,848 normalized full-4-torsion quartets across 13 prime fields, literal doubling tests all 23,088 half-point rows, including both choices of the sign of rs.

```js
function replay(p){
 const m=x=>(x%p+p)%p,R=Array(p).fill(-1),I=Array(p).fill(0);
 for(let x=0;x<p;x++)R[x*x%p]=x;
 for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1){I[x]=y;break;}
 let cards=0,rows=0;const examples=[];
 for(let a=2;a<p;a++)for(let b=a+1;b<p;b++){
  const Q=[0,1,a,b],c=m(b*(b-1)*(b-a)),e=Q.slice(0,3).map(r=>m(-c*I[b-r]));
  const halves=e.map((x,i)=>e.filter((_,j)=>i!==j).map(y=>R[m(x-y)]));
  if(halves.flat().some(r=>r<0))continue;
  cards++;
  const A=m(-e.reduce((s,x)=>s+x,0)),B=m(e[0]*e[1]+e[0]*e[2]+e[1]*e[2]);
  const dbl=([x,y])=>{if(!y)return null;let s=m((3*x*x+2*A*x+B)*I[m(2*y)]),X=m(s*s-A-2*x);return [X,m(s*(x-X)-y)];};
  let N=1;const image=new Set();
  for(let x=0;x<p;x++){const y=R[e.reduce((s,r)=>m(s*(x-r)),1)];if(y<0)continue;N+=y?2:1;const z=dbl([x,y]);if(z)image.add(z[0]);}
  const table=halves.map(([r,s],i)=>[1,-1].map(sign=>{rows++;const x=m(e[i]+sign*r*s),sig=e.map(z=>Number(R[m(x-z)]<0));
   if(image.has(x)!==sig.every(z=>!z))throw Error('halve');return sig;}));
  if(p===73&&((a===2&&b===72)||(a===3&&b===4)))examples.push({Q,N,e,table,edges:Q.flatMap((x,i)=>Q.slice(i+1).map(y=>R[m(y-x)]>=0))});
 }
 return {p,cards,rows,examples};
}
const out=[13,17,29,37,41,53,61,73,89,97,101,109,113].map(replay);
console.log(out.reduce((s,x)=>s+x.cards,0),out.reduce((s,x)=>s+x.rows,0),out.find(x=>x.p===73).examples);
```
