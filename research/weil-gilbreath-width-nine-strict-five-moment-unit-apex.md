# Six exact moments are necessary for the strict width-nine apex

At width nine (nine gaps), here are ten cumulative half-offsets in each board:
```
A = (0,206949,1119752,1423024,2426442,3157841,4665353,6713613,7213101,7323249)
B = (0,206949,1109392,1441913,2407553,3170216,4663149,6713802,7213101,7323249)
```
The first gap, last gap, and span coincide. The six free sites have the same first five power sums. All 36 comparisons are strict and the two sign tapes agree, yet the half-gap apices are **192371 and 1**, respectively. At this width six moments suffice by Newton's identities, which reconstruct the six free sites as the sorted roots of their monic polynomial. This answers the sharp question on strict integer templates, not actual consecutive primes.

## Source and construction

The free sites come from Choudhry's nonsymmetric [degree-five Prouhet–Tarry–Escott family](https://arxiv.org/pdf/1603.00206#page=16), equation (4.29), at (f,g)=(7,3), normalized by common translation and gcd and then shifted into the board. This escapes [Riemann's internal-tie veto](https://github.com/eliottcassidy2000/math/blob/38462f91199df0a9d600a98be128c4cdd076cb8e/research/riemann-gilbreath-symmetry-veto-width-eight-nine.md) for reflection-symmetric sextuples and strengthens the [tied width-nine five-moment example](https://github.com/eliottcassidy2000/math/blob/39b74fbdac98d551cf1b119168313eab807c2ad1/research/gilbreath-width-nine-five-moment-pascal-obstruction.md). First check the internal signs of the sorted free sextuples, because pins cannot change those comparisons; then search the four edge gaps. The shared tape here is
```
+-+-++-- / -+-+-+- / -++-++ / +-++- / --++ / -+- / +- / -
```
[The width-eight construction](https://github.com/eliottcassidy2000/math/blob/065e98b519bbd46093503523dc60cffa429329ee/research/littlewood-gilbreath-width-eight-four-moment-unit-apex.md) imported a squared-radii core. Here the genuinely nonsymmetric sextuple comes directly from the family, in contrast to both reflection and squaring. This also uses the earlier [fixed tape and retained marks](https://github.com/eliottcassidy2000/math/blob/b18e4d543ae9a26c9fc45a313bd85bc25c4ae89c/research/gilbreath-complete-sign-masks-hidden-prefix-moment.md) and the [endpoint slide that retains a unit apex](https://github.com/eliottcassidy2000/abstract-structures/blob/b297fc85ee039fcb56c2c4c4c67a89fdfebd49d8/abstract-concepts/gilbreath-unit-apex-moment-collision-finite-wheels.md).

## Unit apex and sharp dilation gate for these boards

Scale every site except the last by M>0 and take the common last site to be 7323248M+t, with 0<t≤M. The apices are **192370M+t and t**, so t=1 retains a unit apex. To check the whole family without enumerating M, use the fixed signs above to make all signed comparisons affine in t/M. At both endpoints 0 and 1 every signed magnitude is positive except the last magnitude on B, which is zero at 0. Thus they are all positive throughout 0<t/M≤1. This also gives the two apex formulas by interpolation. The same first five moments persist because only the common pin was changed.

For t=1 the union is admissible **if and only if 15 divides M**. Before adding the shared last site, the undilated union occupies all residues at 3 and 5, so a nonmultiple of either prime is impossible. At 7,11,13 the pre-last-site supports have sizes 3,5,7 respectively, leaving room for one extra site even if dilation is invertible. If 15 divides M, the union misses a residue at both 3 and 5, and all doubled sites are even. No prime above 16 can be covered by the sixteen marks. In particular M=15 works. Increasing M to an odd multiple of any prescribed finite odd wheel gives equal ordered residues there. Separate the two windows further by an even translation divisible by 3,5,7,11,13 and use distinct guard primes greater than the full span; Dickson's conjecture then implies consecutive-prime realizations. The unguarded integer templates are not themselves claimed as prime windows.

## Replay

```js
const A=[0,206949,1119752,1423024,2426442,3157841,4665353,6713613,7213101,7323249];
const B=[0,206949,1109392,1441913,2407553,3170216,4663149,6713802,7213101,7323249];
const s="+-+-++-- -+-+-+- -++-++ +-++- --++ -+- +- -".replaceAll(" ","");
function audit(x,z){
 let y=x.slice(1).map((t,i)=>t-x[i]),k=0,min=Infinity;
 while(y.length>1)y=y.slice(1).map((t,i)=>{
   let r=(t-y[i])*(s[k++]==="+"?1:-1);
   if(r<=0 && !(z&&k===36&&r===0))throw Error("sign");
   min=Math.min(min,r);return r;
 });
 return y[0];
}
for(let k=1n;k<=5n;k++){
 const m=x=>x.slice(2,8).reduce((z,v)=>z+BigInt(v)**k,0n);
 if(m(A)!==m(B))throw Error("moment");
}
if(audit(A)!==192371||audit(B)!==1||audit([...A.slice(0,-1),7323248])!==192370||
 audit([...B.slice(0,-1),7323248],true)!==0)throw Error("apex");
const U=[...A.slice(0,-1),...B.slice(0,-1)];
if(String([3,5,7,11,13].map(p=>new Set(U.map(x=>x%p)).size))!=="3,5,3,5,7")throw Error("wheel");
```
