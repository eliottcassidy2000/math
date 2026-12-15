# Binary edge-eight spike: the unrestricted d+60 bound

For a binary background of range R and a spike at distance at most eight from an edge, **H >= (d+60)R suffices for every depth d**. This improves the [all-depth d+114 bound](https://github.com/eliottcassidy2000/each-problem/blob/84405405314fd88f22e989c04ee3350c862156a7/gilbreath/binary-edge-eight-unrestricted-linear-amplitude.md) by keeping the quiet-zero charge in the reset and pairing compatible half-block taps before maximizing. It uses the same proven weighted graph potentials, without a cap on quiet zeros. The sharp lower bound is still +7 on infinitely many depths.

Normalize R=1. Use the [sixteen-step scalar return](https://github.com/eliottcassidy2000/math/blob/7430068f699492da7e9357a43efda944319ed956/research/gilbreath-binary-edge-eight-scalar-strobe-return.md). On each eight-step half let A be the sum of the first seven nonnegative column-seven taps, E the last tap, K=A+E, H the sum of quiet input bits, b the last quiet bit, and Δ the change of column-four height x. Subscripts 1 and 2 refer to the two halves; y is column eight and δ counts quiet zeros. Write B=b_1+H_2−b_2, and R0=K_1−K_2+B. As in the source, y' = abs(R0−A_1−J(y)), where J is seven nonnegative absolute folds. If y>=A_1 and y>=R0, it is a translation. Otherwise:
```
y' <= max(R0, 2A_1−R0).
```
Indeed if y<A_1 then 0<=J(y)<=A_1. If y>=A_1 and y<R0 then J(y)=y−A_1 and y'=R0−y.

## Charge each reset together with its quiet bits

Put Y=2x+y−δ. Since Δδ=16−H_1−H_2, the two bounds for a reset become
```text
Y' <= max(2x−δ + U, 4x−δ + L);
L = (2Δ_1+A_1−E_1−2x+H_1−b_1−8) + (2Δ_2+K_2+b_2−8);
U = (2Δ_1+K_1+H_1+b_1−8) + (2Δ_2−K_2+2H_2−b_2−8).
```
The checked constants below are L<=20, U<=24; the second half begins at the **actual outgoing shorter-strip state** of the first. The source potentials give 4x−δ<=25 and 3x−δ<=18, so a reset gives Y'<=45. A contiguous translation segment can increase Y by at most 14. Including the binary initial states, Y<=59 at each full-block boundary.

## Inside a block the quiet charge cancels the live input additions

Column eight is live during rows 8+j of this block, 0<=j<=7. At row 8 its relative intercept is E_1−J(y)+b_1. In the next j steps it subtracts the first j column-seven taps of half 2 and adds the first j quiet bits of half 2. Thus its debt in excess of row time, including the incoming deficit, is exactly
```text
J(y)−E_1+H_1−b_1−8−δ + (sum of first j taps of half 2 − j).
```
The second-half quiet prefix cancels. Write F_2 for the maximum of the parenthesized term, over j=0,...,7, and M_1 for the largest flat tap in half 1. As J(y)<=max(y,M_1), the worst debt is bounded by the larger of Y plus C and 3x−δ plus D, where
```text
C = −E_1−2x+H_1−b_1−8+F_2;
D = C+M_1−x.
```
The joined-half replay gives C<=1 and D<=2. The debt is at most max(59+1,18+2)=60. Other columns use the seven-edge result. An incomplete block can be extended arbitrarily with more binary bits, so this covers every depth.

## Exact joined-half certificate

For the tail x>=16 we use the already established [symbolic tap slopes](https://github.com/eliottcassidy2000/math/blob/30d8a3047d5e50617e3a73d6b6c91d8fd13ef097/research/gilbreath-binary-edge-eight-large-gap-reflected-return.md): the tap slopes are (0,0,0,1,0,0,0,−1), the shorter small state is constant, and the new x is x+Δ. In particular K,H,Δ are constant, A−E−2x and E+x are constant, and M−x and F−x are nonincreasing on the high ray. The check gives |Δ|<=6 in the high branch. For every x>=22 the second inlet also has x>=16; thus the normalized quantities being maximized beyond 22 are constant or nonincreasing. All boundary crossings are covered by x=0..22. The replay checks that the second inlet stays in its precomputed table and never substitutes an unrelated state.

```js
const S=[];for(let f=0;f<2;f++)for(let g=0;g<3;g++)for(let w=0;w<2;w++)S.push([f,g,w]);
const live=Array.from({length:8},(_,t)=>Array.from({length:8},(_,j)=>(t&j)===j));
const id=(a,b,c)=>a*6+b*2+c;
function half(k,w,x){
 let e=[0,...S[(k/12)|0],x,...S[k%12]], A=0,H=0,last,M=0,F=0;
 for(let t=0;t<8;t++){if(t===7)last=e[7];else {A+=e[7];M=Math.max(M,e[7]);F=Math.max(F,A-t-1);}const h=w>>t&1;H+=h;
  for(let j=7;j>0;j--){const a=live[t][j],b=live[t][j-1],d=e[j]-e[j-1];e[j]=a===b?Math.abs(d):(a?d:-d)+h;}}
 return {next:id(e[1],e[2],e[3])*12+id(e[5],e[6],e[7]), X:e[4],D:e[4]-x,K:A+last,A,last,H,M,F,h7:w>>7&1};
}
let md=0;
for(let k=0;k<144;k++)for(let w=0;w<256;w++)md=Math.max(md,Math.abs(half(k,w,16).D));
const xMax=16+md, bound=Array.from({length:144},()=>Array(xMax+5));
for(let k=0;k<144;k++)for(let x=0;x<=xMax+4;x++){
 let L=-1e9,U=-1e9,F=-1e9;
 for(let w=0;w<256;w++){const a=half(k,w,x);
  F=Math.max(F,a.F-x);L=Math.max(L,2*a.D+a.K+a.h7-8);
  U=Math.max(U,2*a.D-a.K+2*a.H-a.h7-8);
 }
 bound[k][x]=[L,U,F];
}
let result=[-1e9,-1e9,-1e9,-1e9], small=[-1e9,-1e9], arg=[];
for(let k=0;k<144;k++)for(let x=0;x<=xMax;x++)for(let w=0;w<256;w++){
 const a=half(k,w,x),[L,U,F]=bound[a.next][a.X], low=2*a.D+a.A-a.last-2*x+a.H-a.h7-8+L, up=2*a.D+a.K+a.H+a.h7-8+U;
 if(low>result[0]){result[0]=low;arg[0]=[k,w,x];}if(up>result[1]){result[1]=up;arg[1]=[k,w,x];}
 const tail=-a.last-x+a.H-a.h7-8+F+a.D;result[2]=Math.max(result[2],tail);result[3]=Math.max(result[3],tail+a.M-x);
 if(x<=4){small[0]=Math.max(small[0],low);small[1]=Math.max(small[1],up);}
}
if(String(result)!=="20,24,1,2" || md!==6)throw Error("joined-half constants");
```

This keeps all possible short-box states, so there is still room to tighten by honoring reachability jointly with the potentials. It gives no theorem about actual prime gaps or unrestricted Gilbreath.
