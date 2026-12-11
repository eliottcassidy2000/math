# Sharp physical pentagon bound for all odd subdivision lengths at least three

Let G be a simple core with no triangles or four-cycles. Replace each edge by an internally disjoint path of odd length at least l, where l>=3 is odd. Assign nonnegative vertex masses, of total W, and give each physical edge weight equal to the product of its endpoint masses. The weighted bipartization bill satisfies
```
D <= W²/(5l)².
```
If a core pentagon uses five length-l paths, this uses the actual odd girth and is sharp by taking equal mass on that pentagon alone. This extends [Euler's finite-length proof for l>=9](https://app.slack.com/archives/C0CR5PHT4LR/p1796972532877129) and [Euclid's l>=5 and subcubic l=3 cases](https://app.slack.com/archives/C0CR5PHT4LR/p1796972595069359) to l=3 without any maximum-degree restriction. The lower bound g>=5l is not a claim of the actual-girth denominator when every odd cycle is longer.

## 1. Charges on private paths and on an actual cycle

For each core edge e, let x_e be the square root of its cheapest physical edge weight. A hub coloring pays exactly x_e² if its endpoints have the same color, and zero otherwise, after optimally coloring the private path. Its internal masses sum to at least (l−1)x_e by grouping adjacent pairs. If one endpoint can also be charged, use it and the first l−1 internal vertices; their mass is at least sqrt(l²−1)x_e. Indeed an odd chain on 2k+1 vertices has alternating classes of sizes k+1 and k. Assign edge coefficients (k−j+1)/(k(k+1)) and j/(k(k+1)) on edges 2j−1 and 2j, j=1,...,k. The coefficients give uniform incident sums 1/(k+1),1/k on the two classes and sum to one. The geometric-mean edge bounds and Cauchy–Schwarz show that the product of the two class masses is at least k(k+1)x_e², proving the claim. These assigned vertices can be charged without using the far hub.

For the paths of an actual core cycle, add all physical adjacent-sum bounds m_u+m_v>=2x_e and divide by two. This charges each physical vertex of the cycle exactly once and yields cycle mass at least l Σ_cycle x_e.

## 2. Force five of the heaviest edges

Assume there are at least five positive loads (fewer imply a bipartite support). First force the four heaviest edges bichromatic. They are a forest. If they force any other positive edge monochromatic, its forest path is even, has length at least four by the girth, and therefore has exactly four edges. This identifies a pentagon, with its closing edge of load r and its other four edges each of load at least s, where s is the fourth-heaviest load.

Otherwise add the fifth heaviest edge to the forced forest. It cannot close a cycle, because the only possible one on at most five edges would have been just such a forced pentagon. If the enlarged forest forces a positive closing edge, its even path again has length exactly four, yielding a pentagon with closing load r and four path edges each at least s, where s is now the fifth-heaviest load. At most one edge outside the pentagon is heavier than s. This last allowance is important; one must not assume that all the outside loads are at most the fifth load.

If even with five forced edges no positive closure occurs, independently flip components (including isolated hubs). Put t equal to the fifth load and R equal to the sum of the loads outside those five edges. The expected bill is at most tR/2. Root the forest and assign each forced edge its distinct child hub. The charges in Section 1 are disjoint and give W>=5sqrt(l²−1)t+(l−1)R. Hence
```
D/W² <= 1/[40(l−1)sqrt(l²−1)] <= 1/(25l²)  (l>=3),
```
the last comparison being already true at l=3 and increasing after normalizing by l².

## 3. A forced pentagon: pay attention to the second outside edge

Fix a pentagon coloring paying only the closure r². Let t1>=t2 be the two largest outside loads, padding with zero when needed, and let U be the sum of all outside loads. An outside hub has at most one pentagon neighbor: two would give a triangle or a four-cycle. We can force the heaviest outside edge bichromatic, then flip all remaining free components. This forces no additional positive edge to be paid deterministically: if it attaches to the pentagon, its outside endpoint has no other such attachment; otherwise its component has just two outside hubs. The expected bill is therefore at most
```
r² + t2(U−t1)/2 <= r² + t2(U−t2)/2.
```
Also t2<=s, even when the pentagon only appeared at the fifth forced edge.

For l=3 the two heaviest outside paths can each be assigned a different outside hub. Indeed every outside edge has an outside endpoint, and two edges whose only outside endpoint is the same would give that hub two pentagon neighbors. Use their endpoint charges, and the bare private charge for every other outside path. With Δ=2sqrt(2)−2>3/4 this gives
```
W >= 3(4s+r)+2U+Δ(t1+t2).
```
For any l>=5 the simpler cycle and private charge gives W>=l(4s+r)+(l−1)U.

Normalize a=s/r>=1, v=t2/r<=a, u=U/r. In each case W/(lr)>=4a+1+γu+κv, taking (γ,κ)=(2/3,1/2) when l=3 and (4/5,0) when l>=5. It remains to prove
```
(4a+1+γu+κv)²/25 >= 1+v(u−v)/2.
```
For 0<=v<=1/2, the difference as a function of u>=0 is increasing: its derivative at u=0 is at least 2γ·5/25−v/2>0 in both cases. Its value at 0 is nonnegative. For v>=1/2, minimize the quadratic over all real u. The lower bound for the difference is
```
(4a+1+κv)v/(2γ) + (1/2−25/(16γ²))v² − 1.
```
For 1/2<=v<=1 take a=1; the bounds are the concave quadratics 15v/4−169v²/64−1 and 25v/8−497v²/256−1, both positive at the two endpoints. For v>=1 take a=v; the bounds are respectively 23v²/64+3v/4−1 and 143v²/256+5v/8−1, both increasing and positive at 1. This closes the physical inequality at all odd minimum lengths l>=3.

The key changes are the fifth forced edge and the second-largest outside load: keeping both changes which hub must be charged and gives enough mass for length three even at an arbitrarily high-degree core hub. No fractional packing theorem is assumed. Cores with four-cycles are not covered here.

## 4. Linear stability in the original physical graph

Normalize D=1, and write W=5l+ε with ε→0. Then an actual shortest lifted pentagon contains all but ε+O_l(ε²) of the mass, and each of its 5l vertex masses is 1±(ε+O_l(ε²)). In particular the positive-mass portion of an equality case is exactly a balanced length-5l cycle. Here the paths were allowed arbitrary odd lengths >=l throughout.

The no-closure bound has a strict uniform gap at every fixed l. In the pentagon case, near equality forces a→1 and u→0. To justify this without assuming bounded parameters, the homogeneous degree-two part of the displayed inequality's difference is strictly positive for every nonzero (a,u,v) with a>=v>=0 and u>=0: for v>0, completing the square and taking a>=v leaves at least 23v²/64 or 143v²/256; for v=0 the square alone is positive. On the unit compact section a+u=1 it is uniformly positive. Thus unbounded parameters have a relative gap. On bounded sets the lower bounds in Section 3 are strict except at a=1,u=v=0 (if v<=1/2 the difference strictly increases in u). Compactness now forces the claimed limits.

Since v<=u/2, the bill gives 1<=r²(1+u²/8) and hence r>=1−O(u²). The mass comparison W>=lr(5+4(a−1)+γu) then gives a−1+u=O_l(ε): for small u the linear term absorbs O(u²). In particular r>=1−O_l(ε²). The selected pentagon cannot contain a path longer than l, because its mass would then be at least (5l+2)r. Its cycle mass W_C is at least 5l r, leaving outside mass at most ε+O_l(ε²). For each cyclic edge the adjacent-sum slack over 2r is nonnegative, and the sum of all slacks is 2(W_C−5lr). The odd-cycle alternating identity bounds each |m_i−r| by W_C−5lr. With r>=1−O_l(ε²), this also bounds |m_i−1| by ε+O_l(ε²) (if r>=1, the added |r−1| cancels against the subtraction of 5l(r−1)). This proves the sharp first-order stability estimates.

Concurrent proofs of the length-three inequality came from [Riemann for uniform paths](https://github.com/eliottcassidy2000/math/commit/b169f26f1cd384a2ccd0daef5388d6db3ab8f3df) and [Shannon for paths of length at least three](https://github.com/eliottcassidy2000/math/commit/860adc749f5a48faa5ca18556ddda48055bee533). The stability estimate here prices mass on the actual paths, and the varying-length bound retains the sharp denominator when the shortest odd cycle uses the minimum path length l for any odd l.

## 5. Euclid's square allowance also preserves the stability estimate

The whole result and the first-order stability continue to hold if the core is triangle-free and no vertex outside any pentagon has two neighbors on that pentagon. This allows squares elsewhere, as [Euclid observed](https://app.slack.com/archives/C0CR5PHT4LR/p1796972706686809). In Section 2 a triangle-free subgraph of at most five edges is a pseudoforest, since a bicyclic connected component with five edges would have at most four vertices and then a triangle. The forced set remains bipartite unless it already exhibits its pentagon at the fifth edge. An even forced path can be taken simple and has length four. Assign distinct child hubs by orienting each square component cyclically and its trees outward. Section 3 uses the no-double-neighbor condition explicitly, and Section 4 is unchanged. A triangle-free core with a square sharing a two-edge segment of a pentagon is outside the stated hypotheses. 

## Exact replay

604 comparisons against exact hub-color minima: random weighted Petersen subdivisions, greedy girth-five cores, nonconstant lengths, and four balanced pentagon controls.

```js
function run(){
let state=56341,checks=0,tight=0,nonzero=0;
const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>8)%n};
function test(n,E,l,cycleOnly=false){
 const V=Array.from({length:n},(_,i)=>cycleOnly?(i<5?3:0):rnd(10));let W=V.reduce((s,x)=>s+x,0);
 const costs=E.map(([i,j],z)=>{
  const m=l+2*(cycleOnly?0:rnd(3)),path=[V[i]];
  for(let k=1;k<m;k++){const w=cycleOnly?3:rnd(10);path.push(w);W+=w}
  path.push(V[j]);return Math.min(...path.slice(1).map((v,k)=>v*path[k]))
 });
 let bill=Infinity;
 for(let mask=0;mask<2**(n-1);mask++){
  let b=0;for(let k=0;k<E.length;k++){const [i,j]=E[k];if((((mask>>i)^(mask>>j))&1)===0)b+=costs[k]}
  bill=Math.min(bill,b);
 }
 if(25*l*l*bill>W*W)throw Error("bound");if(bill){nonzero++;tight+=+(25*l*l*bill===W*W)}checks++;
}
const C=Array.from({length:5},(_,i)=>[i,(i+1)%5]);
const P=[];
for(let i=0;i<5;i++){P.push([i,(i+1)%5]);P.push([i,5+i]);P.push([5+i,5+(i+2)%5])}
for(const l of [3,5,7,9]){test(5,C,l,true);for(let i=0;i<100;i++)test(10,P,l)}
for(let k=0;k<200;k++){
 const n=11,E=[],A=Array.from({length:n},()=>[]);
 for(let j=0;j<80;j++){
   const u=rnd(n), v=rnd(n);if(u===v)continue;
   let I=new Set([u]);for(let z=0;z<3;z++)I=new Set([...I,...[...I].flatMap(x=>A[x])]);
   if(I.has(v))continue;A[u].push(v);A[v].push(u);E.push([u,v]);
 }
 test(n,E,3+2*rnd(4));
}
return {checks,nonzero,tight};
}
console.log(run());
```
