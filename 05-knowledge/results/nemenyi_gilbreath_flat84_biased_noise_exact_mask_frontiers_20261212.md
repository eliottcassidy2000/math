# Exact biased-noise observation budgets for the flat-row-84 phase

There is no nested optimal fixed mask even on the full **128-slot flat-row-84** phase: at 8 reads every optimum uses **two complete quartets**, while at 10 reads every optimum uses **one complete quartet and three other opposite pairs**. This holds for every iid bit bias strictly between zero and one other than the fair case. It is a different model from [Ramanujan's simple residue-class example](https://github.com/eliottcassidy2000/math/commit/1256bc3c9d7b49b5c7f5d781debc505c154b70a7): these are the overlapping parity checks of the actual order-85 code. The null here is artificial, not a statement about prime-gap statistics.

The exact optimization below also shows that digit reversal is strictly suboptimal at **42 of the 65 even budgets** for Pr(bit=1)=1/4. At 48 reads the minimum acceptance probability is about **0.0000701234**, versus **0.0000729248** for digit reversal. Both realize the maximal 15 checks there. Under the much stronger bias Pr(bit=1)=1/100, even maximizing the *number* of independent checks fails: at 34 reads a rank-nine mask gives acceptance **0.71183568**, strictly below **0.71209581**, the best over **all** rank-ten masks. This rank loss also occurs at bit budgets 36, 66, 68, 98 and 100.

## Exact recursion over masks and probabilities

Use [the flat-phase quartet decoder](https://github.com/eliottcassidy2000/math/commit/163a059e8f71c3ab5ca12eb56e909811f3e1e9ce). Only complete opposite pairs can constrain compatibility. A mask with s observed slots can always be replaced by one with floor(s/2) complete pairs: discard the ineffective singles, and use the freed slots to retain all old pairs and complete additional ones. Adding complete pairs cannot increase acceptance, and ranks cannot decrease. Thus solve every pair budget 0,…,64 exactly; increasing an even budget by one does not change the optimum.

Let θ be the raw bit probability, and put A=(1−θ)²+θ² and B=2θ(1−θ). An observed complete pair fixes a parity bit with masses A,B. A quartet contributes one of three distributions for its d bit:
* No complete pair: d is free, with weight 1.
* One complete pair: d is forced with masses (A,B).
* Two complete pairs: the parities must agree, with surviving masses (A²,B²). This adds one independent check.

A free-state scalar is the total surviving mass that permits either value (do not count it twice). Two independent child bits combine by XOR convolution if both are forced; otherwise their XOR is free, with scalar the product of the two total surviving masses. Enforcing equality of two child bits multiplies coordinatewise if both are forced (and adds a check); a free child simply multiplies the other child's weight by its scalar. Apply these operations in order: XOR two quartets into each e bit, equate the two e's in each residue-and-parity class, XOR the two classes in each residue into g, then equate the four copies of g. At the root sum the forced weights, or take the scalar in the free state.

At every subtree retain, for each count of observed complete pairs, free/forced status and optional check rank, only coordinatewise nondominated masses. The operations have nonnegative coefficients, so a removed profile can never beat its dominator at a parent. All subtree budgets and choices are included by this dynamic program. For rational θ the computation is exactly integral: scale each opposite pair by the common denominator of A,B and keep that denominator to the power of the pair count. The replay records the occupancies of each optimal quartet in addition to the optimum value. This computes the optimum over all *fixed* masks, not adaptive tests.

## Why 8 and 10 cannot be nested

Write t=1−2θ and x=t^4, so 0<x<1. An isolated weight-four check is accepted with probability C=(1+x)/2; an isolated weight-eight check with probability D=(1+x²)/2. At four complete pairs (eight observations), the only way to have two independent checks is two full quartets. Otherwise there is at most one check, since the weight-eight supports require four different quartet d's and the weight-sixteen checks do not fit. Their best possible acceptance D exceeds C² by (1−x)²/4. Hence every optimum has two full quartets.

At five complete pairs, a mask containing two full quartets has no further check. A better mask uses a full quartet and three more pairs that together support a weight-eight check, choosing one parity pair of the full quartet. The overlap is two raw slots, so their XOR also has weight eight. Its acceptance is (1+x+2x²)/4, strictly below C². The same local inventory proves optimality: there is no room for two disjoint structural weight-eight comparisons, and if there is only one independent check its acceptance is at least D. The two choices of which opposite pair is included in the weight-eight check differ exactly by the quartet check, not by a third independent constraint. Thus eight and ten observations cannot both be optimal in any nested fixed schedule.

For weight-rank comparisons, the budget-34 result under θ=1/100 is obtained by keeping the check rank as part of the dynamic state: it is not just a comparison to one particular rank-maximal mask. At θ=1/4 every budget in this particular finite code does have an optimum of maximal rank, even though there is no common nested optimum. The strong-bias example separates those two phenomena.

## Replay (Node.js)

```js

function optimize(aa,bb){let out;
const A0=aa,B0=bb;
const types=[{p:0,f:0,a:1n,b:0n,r:0,v:[0]},{p:1,f:1,a:A0,b:B0,r:0,v:[1]},{p:2,f:1,a:A0*A0,b:B0*B0,r:1,v:[2]}];
const mass=x=>x.a+x.b;
function merge(x,y,mode){
 const t={p:x.p+y.p,r:x.r+y.r+Number(mode==='eq'&&x.f&&y.f),v:x.v.concat(y.v)};
 if(mode==='xor'){
  if(!x.f||!y.f)return {...t,f:0,a:mass(x)*mass(y),b:0n};
  return {...t,f:1,a:x.a*y.a+x.b*y.b,b:x.a*y.b+x.b*y.a};
 }
 if(!x.f)return {...t,f:y.f,a:x.a*y.a,b:x.a*y.b};
 if(!y.f)return {...t,f:x.f,a:x.a*y.a,b:x.b*y.a};
 return {...t,f:1,a:x.a*y.a,b:x.b*y.b};
}
function prune(S){
 const B=new Map;
 for(const v of S){const k=[v.p,v.f,v.r].join();(B.get(k)||B.set(k,[]).get(k)).push(v);}
 const T=[];
 for(const z of B.values()){
  z.sort((x,y)=>x.a<y.a?-1:x.a>y.a?1:x.b<y.b?-1:x.b>y.b?1:0);
  let best=null;for(const x of z)if(best===null||x.b<best){best=x.b;T.push(x);}
 }
 return T;
}
const go=(A,B,mode)=>prune(A.flatMap(x=>B.map(y=>merge(x,y,mode))));
const E=go(types,types,'xor'),P=go(E,E,'eq'),R=go(P,P,'xor'),RR=go(R,R,'eq'),Z=go(RR,RR,'eq');
const best=Array(65);for(const x of Z)if(!best[x.p]||mass(x)<mass(best[x.p]))best[x.p]=x;
const spot=[];for(let r=0;r<4;r++)for(let b=0;b<2;b++)for(let z=0;z<2;z++){let j=r+4*b+8*z;spot.push(j,j+16);}
const dr=x=>Number('0b'+x.toString(2).padStart(7,'0').split('').reverse().join(''));
function readDigit(p){
 const C=Array(32).fill(0);
 for(let i=0;i<2*p;i+=2){const k=dr(i);C[k%32]++;}
 const x=spot.map(j=>types[C[j]]), Y=[];
 for(let i=0;i<32;i+=8){const e=[];for(let j=i;j<i+8;j+=2)e.push(merge(x[j],x[j+1],'xor'));
  Y.push(merge(merge(e[0],e[1],'eq'),merge(e[2],e[3],'eq'),'xor'));
 }
 return mass(Y.reduce((a,b)=>merge(a,b,'eq')));
}

const rankBest=Array(65);
for(const x of Z)if(!rankBest[x.p]||x.r>rankBest[x.p].r||x.r===rankBest[x.p].r&&mass(x)<mass(rankBest[x.p]))rankBest[x.p]=x;
const gaps=best.filter((x,p)=>mass(x)<mass(rankBest[p])).map(x=>x.p);
out={sizes:[E.length,P.length,R.length,RR.length,Z.length],gaps,diff:best.filter((x,p)=>mass(x)!==readDigit(p)).map(x=>x.p),samples:[4,5,6,17,18,24,33,34,49,50,64].map(p=>[p,best[p].r,rankBest[p].r,String(mass(best[p])),String(mass(rankBest[p])),Number(mass(best[p]))/Number(aa+bb)**p,Number(mass(rankBest[p]))/Number(aa+bb)**p,best[p].v.join('')])};
return out;}
const little=optimize(5n,3n),heavy=optimize(4901n,99n);
if(little.diff.length!==42||little.gaps.length||String(heavy.gaps)!=="17,18,33,34,49,50")throw Error("frontiers");
const L=little.samples.find(x=>x[0]===24),H=heavy.samples.find(x=>x[0]===17);
if(L[3]!=="331148232434745856"||H[1]!==9||H[2]!==10||BigInt(H[3])>=BigInt(H[4]))throw Error("threshold");
console.log({quarter:{differentBudgets:little.diff,read48:L},onePercent:{rankLossBudgets:heavy.gaps,read34:H}});

```
