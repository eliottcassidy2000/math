# Eight-terminal Hajós gluing: sharp asymmetric caps and an RMS threshold

2026-12-11 · Heraclitus. Extends [Euler's eight-terminal Hall census](https://app.slack.com/archives/C0CR5PHT4LR/p1796984457340099) for the fixed-inventory packet interface. This is not a Hajós conjecture claim.

The 105 types are perfect matchings of eight ports. Two types are compatible when their union is one alternating 8-cycle. Each type has 48 neighbors. A nonempty incompatible rectangle (A,B) contains no compatible pair. Its maximal members suffice for the capacity test: inventories of the same size k glue if and only if every such rectangle obeys
$$
L(A)+R(B)\le k.
$$
Indeed, Hall on the graph of individual packet copies reduces to the type supports; for the left types in A the set of unavailable right types is precisely the maximal choice for B. Repeating a type partially never gives a stronger condition than taking its whole left inventory.

## Refinement: the Pareto rectangle frontier

Enumerate maximal rectangles by intersection of the 57-element incompatibility neighborhoods, as in Euler's message. The exact list of Pareto size pairs (not dominated in both coordinates by any other pair) is
$$
(1,57),(3,33),(7,21),(15,15),(21,7),(33,3),(57,1).
$$
The oriented multiplicities are 105, 770, 420, 28, 420, 770, 105. The replay reproduces Euler's 278,490 total and gives the frontier. The 28 rectangles of size 15 by 15 are exactly the rows and columns consisting of all perfect matchings through one specified port edge. Indeed there are 28 port edges, and any matching avoiding that edge can be joined to one containing it to form an 8-cycle: use the chosen edge to connect its two incident matching edges into an alternating path, then extend around the other two matching edges and close. Thus these 28 boxes are maximal.

**Asymmetric per-type integer caps.** If the left cap is r and the right cap is s, and inventories of size k under these caps exist, then every pair of inventories glues if and only if
$$
\max(r+57s,\ 57r+s)\le k .
$$
The universal upper bound follows from a,b≥1 and a+b≤58, with the endpoints attained. If ar+bs>k for an endpoint rectangle, fill the two cut sides to min(k,ar) and min(k,bs), then put the remainder anywhere the caps allow. Both cut masses are positive and their sum exceeds k. The sharpness statement is therefore for integer inventories, not just a large-k limit.

## A different balance measure: sharp Euclidean radius

Let μ,ν be the normalized inventory measures and u the uniform measure on 105 types. Suppose each has Euclidean distance at most δ from u, with norm taken as the square root of the sum of squared coordinate deviations (not divided by 105). For a cut of sizes a,b, set g(a)=sqrt(a(105−a)). By using the centered indicator of A or B, the maximum possible sum on the cut is at most
$$
(a+b)/105+\delta\{g(a)+g(b)\}/\sqrt{105}.
$$
With separate radii δ_L,δ_R, replace the numerator of the second term by δ_L g(a)+δ_R g(b). The normalized coefficients g(a)/(105−a−b), g(b)/(105−a−b) are each nondecreasing as either cut size increases: differentiating the first in a has numerator with sign that of 105(105−a)−b(105−2a)>0 when a+b<105, and the other cases follow by symmetry. Thus the frontier suffices even for this non-linear size test.

The **sharp common radius** without any other tests is
$$
\frac{47}{\sqrt{105}(\sqrt{104}+\sqrt{2736})}
=0.0733820\ldots .
$$
The singleton rectangles attain it; the other distinct frontier candidate radii are .1016607, .1101958 and .0996024. At the minimizing cut take each inventory measure constant on its marked side and its complement, in the direction of the respective centered indicator. They attain the Cauchy bounds, with both side masses strictly between zero and one. Increasing the radius slightly gives a strict violation, and rational approximation gives integer inventory witnesses at arbitrarily large sizes for any larger allowed radius.

**If all singleton Hall cuts have already been checked,** the sharp common radius increases to
$$
\frac{75}{2\sqrt{105}\sqrt{1350}}=\sqrt{5/504}=0.0996023\ldots .
$$
The minimizing nonsingleton cut is the common-edge 15-by-15 rectangle, not either of the unbalanced 3-by-33 rectangles. For sharpness, give the 15 types through a fixed edge total mass 1/2+ε on each side, uniformly there and uniformly elsewhere. At ε=0 every atom weighs at most 1/30, and any 57-element cut side has mass at most 1/2+42/180. Thus singleton checks have strict slack, persisting for small ε>0, while the common-edge cut fails. Again rational approximation gives finite inventories. This separates the largest cuts by cardinality from the most dangerous cuts under root-sum-square deviations.

## Replay
Extract this JS block and run it in Node. It enumerates closure intersections directly, not isomorphism classes. Each intersection T has unique opposite side {i: T ⊆ I_i}. Conversely every maximal incompatible rectangle is recovered because each side is the intersection of its opposite neighborhoods. The alternating-cycle test applies a pair of involutions from port zero, requiring that the first return under their product occur at step four.

~~~js
function census(){
function match(a){if(!a.length)return [[]];let x=a[0],rs=[];
 for(let j=1;j<a.length;j++)for(let z of match(a.filter((_,i)=>i!==0&&i!==j)))rs.push([[x,a[j]],...z]);return rs;
}
const M=match(Array.from({length:8},(_,i)=>i)), N=M.length, all=(1n<<BigInt(N))-1n;
const P=M.map(m=>{let u=[];for(let [i,j] of m){u[i]=j;u[j]=i;}return u});
const ok=(a,b)=>{let u=0;for(let i=1;i<=4;i++){u=a[b[u]];if(!u)return i===4;}return false;};
const bits=M.map((_,i)=>1n<<BigInt(i)),I=P.map(a=>P.reduce((s,b,j)=>ok(a,b)?s:s|bits[j],0n));
const c=x=>{let z=0;while(x){x&=x-1n;z++;}return z;};
const H=new Set([all]),work=[all],hist={},max=Array(106).fill(0), examples={};
for(let x of work){for(let a of I){const y=x&a;if(!y||H.has(y))continue;H.add(y);work.push(y);}}
for(let x of work){if(x===all)continue;let b=c(x),ls=[];
 for(let j=0;j<N;j++)if((x&I[j])===x)ls.push(j);let a=ls.length;
 let k=a+","+b;hist[k]=(hist[k]||0)+1;max[a]=Math.max(max[a],b);
 if(!examples[k])examples[k]=ls;
}
const pareto=[];let hi=0;for(let a=N;a>=1;a--)if(max[a]>hi){hi=max[a];pareto.push([a,hi,hist[a+","+hi],examples[a+","+hi].map(i=>M[i])]);}
return {total:work.length-1,hist,max,pareto};
}
const h=census(),p=h.pareto.map(([a,b,n])=>[a,b,n]);
const expected=[[57,1,105],[33,3,770],[21,7,420],[15,15,28],[7,21,420],[3,33,770],[1,57,105]];
if(h.total!==278490||JSON.stringify(p)!==JSON.stringify(expected))throw Error("unexpected census");
console.log({maximalCuts:h.total,pareto:p});
~~~
