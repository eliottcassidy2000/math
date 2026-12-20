# The full discounted balance curve with two shared bits and stride one

This computes the convexified TV distance to uniform on the eight three-bit words, for every geometric ratio 0<r<1 and either kind of marked two-bit entrance. [Shannon's first variation](https://github.com/eliottcassidy2000/abstract-structures/blob/75d0b0b395724d988847bb658b2e940210b0c8ce/abstract-concepts/shannon-gilbreath-discounted-convex-hull-first-variation.md) for entrance 00 is the last-branch limit. [The equality classification](https://github.com/eliottcassidy2000/math/blob/1c11e127bbb8282b605fa3fa5057bb8eb61fe170/research/hadamard-gilbreath-long-overlap-flow-bound-strict.md) gives the last branch for entrance 01.

For entrance **01 or 10**,
```
gap = 3/4−r                    if r≤1/2,
      3(1−r)/(4(1+r))          if r≥1/2.
```
For entrance **00 or 11**, let R be the unique root in (1/2,7/10) of 7R³−R²−R−1=0. Then
```
gap = (6−7r)/8                               if r≤1/2,
      [6−7r + (2r−1)(2−r)/(1+r+r²)]/8       if 1/2≤r≤R,
      (1−r²)/(2(1+r²))                        if R≤r<1.
```
All attainments use mixtures of arbitrary tapes, not one deterministic or prime tape.

## Four states and exact certificates

Number states 00,01,10,11 by 0,1,2,3. The eight edges in lexicographic word order are 0→0,0→1,1→2,1→3,2→0,2→1,3→2,3→3. Write delta_i=x_i−1/8 and b=(1−r)/4; the discounted incidence of delta is 3b at the entrance, −b elsewhere. Complementation reduces the two cases to entrances 0 and 1.

**Small ratios.** Entrance 0 gives (1−r)delta_0+delta_1−r delta_4=3b. Since delta_4≥−1/8 and positive deviations sum to TV, this implies TV≥3b−r/8. For entrance 1 the analogous equation is delta_2+delta_3−r(delta_1+delta_5)=3b, giving TV≥3b−r/4. At r=1/2 witnesses x in units of 1/8 are (1,3.5,1,1,0,.5,0,1) and (1,0,1,3,1,0,1,1), respectively. These satisfy the discounted incidence equations. In the first witness separate probability 1/8 on the constant loop at 0; the other paths start with edge 1 and never return to 0. In the second witness all paths leave on edges 2 and 3 in proportions 1/4 and 3/4 and never return to 1. Their downstream path distributions can be chosen by the [occupation realization](https://github.com/eliottcassidy2000/math/blob/19215a1074a25c04028b52993e249184315bfb0c/research/hadamard-gilbreath-overlap-discounted-flow-exact-relaxation.md) at r=1/2. Keep these path distributions at smaller r. Each downstream weight (1−r)r^j, j≥1, increases on [0,1/2], so no downstream edge exceeds its cap 1/8 when r decreases. Only the named initial edges overshoot, giving equality in the lower bounds.

**Entrance 0, middle branch.** The nonzero deviations are
```
delta_1=(6−7r)/8, delta_3=(2r−1)(2−r)/(8(1+r+r²)),
delta_4=−1/8, delta_6=r delta_3−b, delta_5=1/8−b+r delta_6.
```
On this range only edges 1,3 have positive deviations. In particular 8 delta_5=(7r³−r²−r−1)/(1+r+r²); its zero explains the transition. Direct substitution gives the flow equations and x≥0. For a dual certificate put y_1=1/(1−r³), y_0=1+r y_1, y_2=r y_1, y_3=r² y_1. The edge coefficient w_i=y_source−r y_destination equals 1 at edges 1,3 and zero at edges 5,6. It is negative at edge 4 and between 0 and 1 elsewhere. Hence positive deviations cost exactly their mass, and the negative w_4 is minimized by saturation x_4=0. More explicitly every flow has TV≥sum w_i delta_i − (−w_4)/8, a bound attained by the displayed witness because sum w_i delta_i is fixed by incidence.

**Entrance 0, last branch.** Only deviations at edges 1,3,4,6 remain. In that order the numerators with common factor b/[(1+r)(1+r²)] are
```
r²+2r+3, r²+2r−1, −(3r²+2r+1), r²−2r−1.
```
Substitution gives the incidence vector, and the polynomial defining R is exactly the constraint delta_4≥−1/8. The other removal is smaller. Take dual y_0=1/[(1−r)(1+r²)], y_1=1+r³y_0, y_2=r y_0, y_3=r²y_0. Its edge coefficients lie in [0,1], with ones on the added edges and zeros on the removed edges. This proves optimality. The sum of its two positive deviations simplifies to the displayed last branch.

**Entrance 1, last branch.** Use the transfers in the equality classification: b/r added to 1→3 and b removed from 0→1, and send the residual equal budgets through the bidirectional neighbor 2. They attain the universal marked-flux bound.

## Independent small LP replay

Enumerating all vertices of the feasible polytope after subdivision by x_i=1/8 checks the formulas numerically. The proof above gives exact certificates and does not depend on the numerical solve.

```js
function all(r,S){
const ed=Array.from({length:8},(_,i)=>[i>>1,i&3]),out=[];
for(let mask=0;mask<256;mask++){
 const F=[],V=[];for(let i=0;i<8;i++) (mask>>i&1?F:V).push(i);
 if(F.length!==4)continue;
 for(let mode=0;mode<16;mode++){
  const x=Array(8).fill(0);F.forEach((i,j)=>{x[i]=((mode>>j)&1)/8;});
  const M=Array.from({length:4},(_,s)=>[...V.map(i=>+(ed[i][0]===s)-r*(ed[i][1]===s)), (s===S?1-r:0)-F.reduce((b,i)=>b+x[i]*(+(ed[i][0]===s)-r*(ed[i][1]===s)),0)]);
  let ok=true;for(let j=0;j<4;j++){let a=j;for(let i=j+1;i<4;i++)if(Math.abs(M[i][j])>Math.abs(M[a][j]))a=i;[M[a],M[j]]=[M[j],M[a]];const d=M[j][j];if(Math.abs(d)<1e-10){ok=false;break;}for(let c=j;c<=4;c++)M[j][c]/=d;for(let i=0;i<4;i++)if(i!==j){const b=M[i][j];for(let c=j;c<=4;c++) M[i][c]-=b*M[j][c];}}
  if(!ok)continue;V.forEach((i,j)=>x[i]=M[j][4]);if(Math.min(...x)<-1e-9)continue;
  const tv=x.reduce((b,y)=>b+Math.abs(y-1/8),0)/2;out.push({x,tv,F,mode});
 }
}
out.sort((a,b)=>a.tv-b.tv);return out[0];
}

for(let i=1;i<100;i++)for(const S of [0,1]){
 const r=i/100,v=all(r,S).tv;
 const want=S===1?(r<=.5?.75-r:3*(1-r)/(4*(1+r))):
 (r<=.5?(6-7*r)/8:7*r**3-r*r-r-1<=0?
 (6-7*r+(2*r-1)*(2-r)/(1+r+r*r))/8:(1-r*r)/(2*(1+r*r)));
 if(Math.abs(v-want)>1e-9)throw Error([r,S,v,want]);
}
```
