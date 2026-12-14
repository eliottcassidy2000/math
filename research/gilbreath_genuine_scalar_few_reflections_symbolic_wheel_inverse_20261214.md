# A magnitude-independent wheel inverse for genuine scalar folds with few reflections

The [strong hardness construction for a genuine unit target](https://github.com/eliottcassidy2000/math/blob/014dbb613457594869a2c8b3272ac70af99cbad4/research/gilbreath_genuine_scalar_fold_unit_target_strong_hardness_20261214.md) uses many branch-stable reflected trips. There is a tractable side: **for any fixed bound R on the number of reflective steps, the first wheel radius for a genuine scalar target is computable in polynomial bit complexity and numerical wheel size**. The span locks may cross arbitrarily. This does not require a constant numerical edit radius or separately prescribing all internal wheel phases. It is an algorithm for a positive scalar driver tape, not for forcing it to arise in an actual prime triangle.

## A fold run exports just one affine offset

Let the positive perturbed drivers be a_1,...,a_n and P_i their cumulative sum, P_0=0. Let the actual fold be y_i=|y_(i−1)−a_i| with fixed initial seed x>=0. Call a step j reflective when a_j>y_(j−1); send ties to the subtractive branch. In a subtractive run, the coordinate w=y_i+P_i remains constant. At a reflective step j, the new offset is

    w_new = 2 P_j − w_old.

Now nominate the at most R reflective positions j1<...<jR. Start with w=x. Immediately before each nominated reflection, it is necessary and sufficient for the preceding run and the reflection that

    P_(j−1) <= w < P_j.

Indeed the positive drivers make all earlier cumulative sums in that run no larger than P_(j−1). The last inequality then forces a genuine reflection. After updating the offset at the last reflection, end at the desired T>=0 exactly when P_n=w−T. This last equation certifies all remaining subtractive steps because P_i is increasing and T is nonnegative. If strict chambers are required, exclude ties by tightening the pre-reflection inequality by one whenever there is a nonempty subtractive run, and require T>=1 for a nonempty final subtractive run. The same classification covers the empty reflection set.

## Only the post-reflection prefix values need be integer variables

Fix a shared missed-residue tuple. Enumerate the R reflection positions (or fewer), and enumerate residues modulo W only for the post-reflection prefix values P_j. Write each such value as W m_j+b_j, with integer m_j and fixed b_j. The offsets w are linear in the m_j, with known residues; in particular the threshold inequalities for P_(j−1)<=w and the terminal equality P_n=w−T can be imposed directly. The reflective inequalities involving P_j and w are linear constraints only on the integer m_j. If exact span locks already tie several marked prefixes up to known displacements, at most one integer representative per touched free equality class is needed.

For all other variables use the [unknown-phase threshold lift](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md): H_(i,r)=floor((P_i−r)/W), r=0,...,W−1. Given a bound b=WM+B with B known, the inequality P_i<=b is the family

    H_(i,r) <= M+floor((B−r)/W), for all r,

and equality pins the whole row. Use it for the pre-reflection inequalities and final equation, and pin each marked post-reflection row using m_j,b_j. Wheel avoidance, positivity, exact crossing spans and driver radius bounds are ordinary lifted difference constraints as before. For integer choices of all m_j, every new right side is integral and the remaining continuous graph polytope is integral. Thus any feasible mixed solution lifts to a genuine integer driver tape on the nominated branch, not just a relaxed score.

At fixed radius there are at most R integer variables. In a fixed radius phase, k=Wq+a, include integer q as one further variable; the lifted radius constraints have fixed endpoints and affine constants in q. Minimize q by [Lenstra's fixed-integer-dimensional mixed-programming method, Section 5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=11). Use the top phase a=W−1 to find the first feasible block; exact feasibility is monotone in k, so refine its low phase in O(log W) fixed-radius tests. The explicit branch enumeration contributes O(n^R W^R) for fixed R, besides the common missed-class loop and the lifted graph. This is polynomial for fixed R, not a fixed-parameter bound in R, and it does not cover the unbounded number of reflections in the hardness gadget.

Atlas moves: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/same-address-descent) carries the signed offset along the genuine path; [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) pin only the few reflected boundaries and leave all interior wheel phases free; the [few-heavy-class inverse](https://github.com/eliottcassidy2000/math/blob/7ad4e7b3f1ab117470261d183dfe4c08ca7a05d3/research/gilbreath_wheel_exact_margin_few_heavy_threshold_classes_20261214.md) explains the separate integrality of unmarked variables after a small set of marked coordinates is integral. This differs from the [laminar fixed-radius real-fold decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/779a531496982b1d9c6543080c6d170708e03c0c/cards/marked-ray-escape/gilbreath-laminar-real-fold-constant-radius.md): bounded reflection count replaces laminarity and avoids a numerical radius bound, but is an additional hypothesis about the physical fold.

## Replay of the branch and threshold reductions

The replay tests the offset conditions against literal folds (including ties), and separately verifies the affine threshold-row bounds. The remaining mixed-programming step is established by the integrality argument, not by a numerical solver in this replay.

```js
function folded(g,x){
 const J=[];
 for(let i=0;i<g.length;i++){if(g[i]>x)J.push(i+1);x=Math.abs(x-g[i]);}
 return [J,x];
}
function compressed(g,x,J,T){
 const P=[0];for(const a of g)P.push(P.at(-1)+a);
 for(const j of J){
   if(P[j-1]>x||P[j]<=x)return false;
   x=2*P[j]-x;
 }
 return P.at(-1)+T===x;
}
const mod=(x,m)=>(x%m+m)%m;
function H(x,r,W){return Math.floor((x-r)/W);}
let seed=197260,checks=0,edges=0;
const R=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%m;
for(let t=0;t<2048;t++){
 const n=2+R(6),a=Array.from({length:n},()=>1+R(10)),x=R(31),[K,y]=folded(a,x);
 for(let m=0;m<1<<n;m++){
  const J=Array.from({length:n},(_,i)=>i+1).filter(i=>m>>i-1&1);
  for(const T of [y,y+1]){
    if(compressed(a,x,J,T)!==(J.join()===K.join()&&T===y))throw Error("branch reduction");checks++;
  }
 }
 // Affine bound t <= C entered by its row quotient/residue.
 const W=[3,5,15][R(3)], U=R(101)-50,C=R(101)-50;
 if((U<=C)!==Array.from({length:W},(_,r)=>H(U,r,W)<=Math.floor(C/W)+Math.floor((mod(C,W)-r)/W)).every(Boolean))throw Error("upper");
 if((U===C)!==Array.from({length:W},(_,r)=>H(U,r,W)===Math.floor(C/W)+Math.floor((mod(C,W)-r)/W)).every(Boolean))throw Error("exact");
 edges+=2;
}

if(checks!==174728||edges!==4096)throw Error("replay totals");
```
