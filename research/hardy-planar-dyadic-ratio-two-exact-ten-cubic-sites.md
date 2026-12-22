# Exact dyadic crossover minimum: ten cubic sites at ratio two

This closes the eight-to-ten gap left by the [both-on lower bound](https://github.com/eliottcassidy2000/math/commit/2cdd8e3823c4331b11f8efebdc6480a440929448) and the [ten-vertex construction](https://github.com/eliottcassidy2000/math/commit/f4e9567ea74979082d7107b4eec57fc6ece3b957). In the class of acyclic planar subcubic pure-dyadic crossing boxes with independently transmitted terminal weights 2w,w, the exact minimum is **ten cubic interior vertices** up to suppression of degree-two subdivisions. This even allows arbitrarily smaller dyadic internal weights, not just w and 2w.

## 1. From any such box to an ordered finite rewriting word

Choose one valid lift for each of the three nonzero terminal words H (heavy only), L (light only) and B (both). Take their union. Every used internal edge carries a nonempty activity mask m∈{1,…,7}, whose bits indicate the three states. Normalize w=1; its weight is 2^e for an integer e, possibly negative. Discard unselected edges and suppress internal degree-two vertices (their two positive edge weights and masks agree by conservation). No internal degree-one vertices remain. Every remaining internal vertex has one input and two outputs or two inputs and one output; it satisfies the vector conservation law across the three states.

The two input boundary terminals are consecutive around the disk, as are the two output terminals. Adjoin a common source and sink just outside the disk, connecting the respective two terminal pairs without crossings, and add an outer source-to-sink edge if needed for the conventional definition. In the union every edge is on a directed terminal-to-terminal path (positive acyclic flow), so this is a plane st-DAG. The standard [upward-planarity theorem for plane st-graphs](https://arxiv.org/pdf/2309.01264), appendix A.4, gives an upward drawing preserving its plane embedding; the auxiliary outer edge can then be deleted. A horizontal sweep, with distinct vertex levels, records the ordered crossing edge list. At each cubic vertex it changes by a split of one lane into two adjacent lanes, or the reverse merge. Thus the word rewriting below exhausts *every* acyclic planar cubic box of this kind, not merely a chosen serial gadget architecture.

A lane is written (e,m). Conservation and the pure dyadic weights imply exactly these rules:
* Equal-level split: (e,m)→(e,u)(e,v) with nonempty disjoint masks u,v and u∪v=m.
* Carry split: (e,m)→(e−1,m)(e−1,m).
* The inverse merges.

Why are the rules exhaustive? Each of the three incident edges occurs in at least one chosen word. A selected split either uses one output with exactly the input weight, or uses both with weights summing to the input. Two positive powers of two can sum to a power of two only when they are equal halves. If one output has the same weight as input and the other has a different weight, that other output can never be selected in any state, contrary to the union convention. In the equal-weight case selection of both outputs is impossible, giving the disjoint mask rule. In the carry case all three bits agree.

The initial and final words are
```
(1,5),(0,6)    ->    (0,6),(1,5)
```
where mask 5 selects H and B, mask 6 selects L and B.

## 2. Exact bidirectional distance

The rules are symmetric as undirected moves on ordered words. Although exponent e need not be bounded a priori, each move makes finitely many neighbors; bounded-depth exploration is exact without exponent truncation. Run breadth-first exploration through depth five from each endpoint. The layer sizes at **both** ends are

```
1, 6, 29, 141, 706, 3569.
```

The smallest sum of the two distances at a common state is 10 (there are ten meeting states at that sum). If any path of length ≤9 existed, it would contain a meeting state within radius five of both endpoints. Thus ten cubic sites are necessary even with arbitrary negative internal exponents. Conversely the previously constructed ten-site rule sequence attains this distance with weights only 1 and 2.

Standalone exact replay:
```js
const start="1:5,0:6",goal="0:6,1:5";
function neighbors(s){
 const a=s.split(",").map(x=>x.split(":").map(Number)), out=[];
 const fmt=a=>a.map(z=>z.join(":")).join(",");
 for(let i=0;i<a.length;i++){
  let [e,m]=a[i];
  out.push(fmt([...a.slice(0,i),[e-1,m],[e-1,m],...a.slice(i+1)]));
  for(let mask=(m-1)&m;mask>0;mask=(mask-1)&m)
   out.push(fmt([...a.slice(0,i),[e,mask],[e,m^mask],...a.slice(i+1)]));
  if(i+1<a.length){
   let [f,n]=a[i+1];
   if(e===f){
    if(m===n)out.push(fmt([...a.slice(0,i),[e+1,m],...a.slice(i+2)]));
    if(!(m&n))out.push(fmt([...a.slice(0,i),[e,m|n],...a.slice(i+2)]));
   }
  }
 }
 return out;
}
function reach(s,max){
 let D=new Map([[s,0]]),L=[s],counts=[1];
 for(let i=1;i<=max;i++){
  let N=[];
  for(let u of L)for(let v of neighbors(u))if(!D.has(v)){
   D.set(v,i); N.push(v);
  }
  counts.push(N.length); L=N;
 }
 return {D,counts};
}
let S=reach(start,5),T=reach(goal,5),min=Infinity,meet=0;
for(let [u,d] of S.D)if(T.D.has(u)){
 let z=d+T.D.get(u);
 if(z<min){min=z;meet=0}
 if(z===min)meet++;
}
if(min!==10||meet!==10)throw Error("distance");
console.log(S.counts,T.counts,min,meet);
```

The converse from a word trajectory to an actual gadget is literal: draw parallel lanes in a strip, implementing the adjacent split or merge at one Y-junction at a time. Select edge bits according to its mask for each word. Summation at the boundary prevents swapped unequal-weight bits. Acyclicity prevents spontaneous nonzero flow for the zero state. Degree-two subdivisions may remove parallel arcs if needed without increasing cubic count.

## 3. What the exact state graph retains

This is not merely a finite planar embedding count, nor the earlier equal-weight lane-core lower bound. It reads three actual physical lifts jointly. In particular a state may use type 4 (only both-on) or 7 (all three words) even when neither marginal view alone names that lane. The both-on obstruction is now an exact shortest-path quantity in a finite marked frontier.

Archive connections:
* [Rule 30 forward/backward cone clipping](https://github.com/eliottcassidy2000/math/commit/b53040debf1d9b3537da99f0d6d7c21b80284ab8) retains ordered causal frontier rather than all geometric states.
* [March S271 translucent permutohedral adjacent flips](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49) makes local adjacent operations into an exact distance.
* [Gilbreath disjoint cones forced merger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-disjoint-cones-forced-merger.md) distinguishes geometrical paths from common dependency; the mask is the literal common dependency certificate here.
* [Named ordered transport frontiers](https://github.com/eliottcassidy2000/math/commit/d161775fd1d073461efe3225097267b1024ffe0e) retains the side-order register.

This is a finite proof about weighted circulation gadgets, not a proof that the weighted network is realizable as a tournament J chart. Larger dyadic ratios remain a finite optimization target; the known lower/upper cubic counts are 4m and 6m−2.
