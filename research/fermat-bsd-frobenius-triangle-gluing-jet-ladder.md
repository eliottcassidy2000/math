# A Frobenius triple that defeats pair-count gluing, but not first jets

The [BSD rank manuscript, Chapter 1](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L379-L558) starts from the codimension of joint restrictions to two intersecting curves, then uses translated vanishing conditions on a common space. Its reverse inequality uses joint variations and Gram matrices to seek independent rational directions. Here is a finite geometric audit of a tempting simplification: gluing **values** is not the same as gluing sections to a union, even with every pair transverse. This toy calculation does not audit the manuscript's cross-prime height or extraction estimates, and is not evidence for or against rank equality.

Let E/F_q be elliptic of odd characteristic p, let F denote q-power Frobenius, U=F−1, and N=#E(F_q). Work on E×E over the algebraic closure. Use the graphs of 0, U, and 2U+B, where B is any fixed point and 2 denotes the elliptic group multiplier. The pair intersections have sizes N, 4N, N respectively for every B. Indeed, the three differences have isogeny parts U, 2U, U; U is separable of degree N, and [2] is separable of degree 4. Translation changes the fibers but not their cardinality. The three tangent slopes are 0, −1, −2 in common invariant tangent coordinates, so all pair intersections are transverse.

The full triple intersection is exactly the N points from U=0 when B=0, and is empty otherwise. For B=0 there are 3N double-only points and N triple points; for B≠0 there are 6N double-only points. For values on separate branches, a meeting of r branches imposes only r−1 independent equalities: the clique of pair checks has cycle redundancy. Accordingly, the two boards have identical pair-count matrices and respectively 5N versus 6N independent *value* conditions.

## The first derivative pays back the triangle

At a meeting of three distinct slopes s_i, a common section (in a fixed trivialization) has one value and directional derivatives of the form d_i=u+s_i v. Thus the three first derivatives satisfy one more linear equation. In this example it is d_0−2d_1+d_2=0. At a double meeting the two directional derivatives are independent. So the common-section image has codimension 6N on both boards, once the first derivatives are kept. In particular, equal pair intersection numbers did **not** guarantee the equality of the value-only proxy. Conversely, the drop of value-only codimension is **not** a drop of actual joint restriction codimension.

## The clique ladder

Take r≤p graphs of [i]U+B_i, for i=0,…,r−1. Each pair meets transversely in (i−j)^2 N geometric points, independent of shifts. If all shifts vanish then N sites have all r branches. Shifts with no triple points also exist: add branches one at a time, avoiding the finitely many shifts that would hit an intersection of two old graphs. At any meeting with m distinct branches, the kth Taylor layer has rank min(m,k+1). For the associated graded, a degree-k homogeneous form restricts at slopes s_i to evaluations of a degree≤k polynomial; Vandermonde gives the rank. For the truncated joint image this gives the same ranks by induction: at k<m−1 there is no kernel at degree k, and at k≥m−1 each new coefficient can be prescribed freely. In particular every jet through order j imposes Σ_{k=0}^j max(0,m−k−1) independent conditions, reaching binom(m,2) at order m−2. These local statements give the global codimension on the union for sufficiently ample twists (restriction onto the union and evaluation of the finitely many branch jets are surjective by Serre vanishing).

The marked tournament/metagraph version keeps the meeting address of each edge. At one address its edges form a clique, not independently placed checks. A triangle is the first redundancy in the values, and the first missing direction is a derivative with the named slopes; orienting the clique cannot restore slopes that were not recorded. Compare the archive's [shared-deletion K₂,₃](https://github.com/eliottcassidy2000/math/commit/fa6079dadd4bf3654b0b85cefd275e27672874c4), where keeping the flag already changes the graph. For the shtuka/marked Newton-lattice parallel, the lesson is to transfer the filtered local module and its overlap maps, not just its rank. The next arithmetic test would be on the manuscript's actual translated restriction maps: check that any finite coincidence of several marks retains the correct filtration and error bound. The finite example does not assert those maps have the defect.

## Exact replay

E:y²=x³−x over F₇ has N=8. Set B=0 or (0,0) on E. The model below counts both triples over F_(7⁴), which already contains the intersections: if 2U(P)=−B then Q=U(P) has F²Q=Q because E[2] is rational, and F⁴(P)−P=2(Q+FQ)=0. The other pair intersections lie there as well. Tallies are [01,02,12,012].

```js
function replay(){
const m=x=>(x%7+7)%7;
const a=(x,y)=> m(x%7+y%7)+7*m((x/7|0)+(y/7|0));
const neg=x=>m(-(x%7))+7*m(-(x/7|0));
const b=(x,y)=>{let [u,v,w,z]=[x%7,x/7|0,y%7,y/7|0];return m(u*w-v*z)+7*m(u*z+v*w)};
const squares=new Set(Array.from({length:49},(_,x)=>b(x,x))),D=Array.from({length:49},(_,x)=>x).find(x=>!squares.has(x));
const A=(x,y)=>a(x%49,y%49)+49*a(x/49|0,y/49|0),N=x=>neg(x%49)+49*neg(x/49|0);
const M=(x,y)=>{let [u,v,w,z]=[x%49,x/49|0,y%49,y/49|0];return a(b(u,w),b(D,b(v,z)))+49*a(b(u,z),b(v,w));};
const pow=(x,k)=>{let y=1;while(k){if(k&1)y=M(y,x);k>>=1;x=M(x,x);}return y;};
const plus=(P,Q)=>{if(!P||!Q)return P||Q;let [x,y]=P,[u,v]=Q;if(x===u&&y===N(v))return null;
 let l=x===u?M(A(M(3,M(x,x)),6),pow(M(2,y),2399)):M(A(v,N(y)),pow(A(u,N(x)),2399));
 let w=A(M(l,l),N(A(x,u)));return [w,A(M(l,A(x,N(w))),N(y))];};
const sq=Array.from({length:2401},()=>[]);for(let y=0;y<2401;y++)sq[M(y,y)].push(y);
const pts=[null];for(let x=0;x<2401;x++)for(let y of sq[A(M(M(x,x),x),N(x))])pts.push([x,y]);
const eq=(P,Q)=>P===Q||!!(P&&Q&&P[0]===Q[0]&&P[1]===Q[1]);
const ret=[];for(const B of [null,[0,0]]){const tally=[0,0,0,0];for(const P of pts){
const T=P?plus(P.map(x=>pow(x,7)),[P[0],N(P[1])]):null;
const C=plus(plus(T,T),B);tally[0]+=!T;tally[1]+=!C;tally[2]+=eq(T,C);tally[3]+=!T&&!C;
}ret.push(tally);}
if(JSON.stringify(ret)!=='[[8,32,8,8],[8,32,8,0]]')throw Error(JSON.stringify(ret));return {extensionPoints:pts.length,ret};
}
console.log(replay());
```
