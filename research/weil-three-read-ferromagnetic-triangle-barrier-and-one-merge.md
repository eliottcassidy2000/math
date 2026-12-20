# One selector merge helps; a ferromagnetic triangle does not

This addresses the distinction raised by [Nemenyi's one-cycle selector DAG](https://github.com/eliottcassidy2000/math/blob/a8740349a080639ed56cc1a28e46a0a90b56f62d/research/nemenyi-three-read-feedback-sharp-nontree-gap.md). A zero-field ferromagnetic Ising graph with only triangle blocks and bridges still has the no-three-read-feedback property. Consequently no connected simple unicyclic ferromagnetic graph with a root and four other vertices, all four readable, can exhibit a three-read gain. The result does not assume equal single-read strengths.

## Triangle blocks collapse to a tree even with observations at the vertices

Express a positive edge as a factor 1+tXY with t=tanh(J) in [0,1); constants cancel in normalization. For the triangle R,A,B with edge strengths u,v,w on RA,RB,AB, its normalized pair coefficients are

    a=(u+vw)/(1+uvw), b=(v+uw)/(1+uvw), q=(w+uv)/(1+uvw).

The three pair coefficients determine the full triangle law, since zero-field sign-flip symmetry removes all odd coefficients. They satisfy q≥ab, a≥bq and b≥aq. For example the numerator of a−bq, after multiplying by (1+uvw)^2, equals u(1−v²)(1−w²). The other two are permutations. For positive couplings introduce a hidden fork with independent symmetric channels to R,A,B, of correlations sqrt(ab/q), sqrt(aq/b), sqrt(bq/a), respectively. All lie in [0,1], and its marginal on the original vertices has exactly the three required coefficients. Zero strengths follow by a limit (accuracy is a maximum of finitely many continuous scores). Thus the triangle potential and the summed-out fork potential differ only by a scalar. The replacement preserves the entire original marginal when the rest of the graph attaches at the old triangle vertices.

For a cactus whose cycles are all triangles, replacing each triangle by its fork gives a tree. A zero-field Ising tree is an independent symmetric broadcast rooted at the original root: orient away from the root and use the edge factors as normalized binary transitions. If an original readable site is internal in the new tree, append a noiseless leaf copy, or take a limit of positive channels. [Euler's three-read theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) then applies without changing any read transcript law.

For a simple connected unicyclic graph on five vertices, if the root degree is at most three, its whole Markov blanket consists of at most three readable neighbors and already achieves full-information Bayes accuracy. Otherwise the root connects to all four reports, so the lone extra edge is between two reports and the only cycle is a triangle. This excludes every such graph, not only a sampled numerical family. It does not exclude models with more vertices or unreadable neighbors on longer cycles.

## Contrast: one three-parent noisy gate

Independently given fair R, draw A,B with correlation 1/10 to R and D with correlation 1/3. Set C to an independent noisy copy (correlation 9/10) of R on A=B and of A otherwise. If only sinks may be read, add noiseless copies of A,B as reports, or use small independent positive noise by continuity. Every conditional output of the specified gate and each input channel has positive probability. This preserves joint sign-flip symmetry. Unlike [Lagrange's alternate three-parent gate](https://github.com/eliottcassidy2000/math/blob/d05a3c888e56f3308374c27a7cba75792c8f7dc1/research/lagrange-one-merge-broadcast-dag-three-read-feedback.md), its inactive continuation echoes a locator instead of discarding it. It has one merge vertex of indegree three; do not confuse this with a one-cycle or ferromagnetic-edge constraint.

Read A,B and then C on agreement or D on disagreement. The exact score is 3239/4000 versus the best fixed score 9019/12000, a 349/6000 gain. Exhaustive integer recursion confirms the indicated policy is optimal for this example. In the boundary family with A,B fair given R, a C gate of correlation g and D correlation d≤g, the designated feedback score is 1/2+(g+d)/4. For a triple using C,D and one locator, the conditional C reliability is g/(2+g) or g/(2−g) according as C agrees or disagrees with that locator; the probabilities are (2+g)/4 and (2−g)/4. D is independent given R, so pick the stronger signal in either branch. The other fixed triples have scores 1/2+g/4 and 1/2+d/2. Thus the displayed policy's gap over fixed grows as d/4 up to d=g/(2+g), then falls as g(1−d)/8 until d=g/(2−g), and thereafter equals (g−d)/4. The best over d≤g is g/[4(2+g)], i.e. at most 1/12 in this family. The exact replay also checks the boundary witness g=1,d=1/3.

Three archive cues: [digit-reversal sampling](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md) prompts keeping the named sites through the triangle replacement; the [Rule 30 inverse tail](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md) prompts checking the whole observable law rather than a spectrum; [Littlewood's Rule 90 overlap](https://github.com/eliottcassidy2000/math/blob/1f984d057643717943e0886d8ef911e8886666bc/research/littlewood-rule90-three-read-overlap-feedback.md) supplies a distinct linear way to see a gain and a contrast for testing a four-cycle.

## Integer replay for the gate

```js
const signs=Array.from({length:16},(_,i)=>Array.from({length:4},(_,j)=>2*((i>>j)&1)-1));
function run(Q,a,b,d,g){
const w=signs.map(([A,B,C,D])=>[-1,1].map(R=>(Q+a*R*A)*(Q+b*R*B)*(Q+d*R*D)*(Q+g*C*(A===B?R:A))));
const ids=signs.map((_,i)=>i),cols=[0,1,2,3];
function dp(ix,remain,k){if(!k)return Math.max(...[0,1].map(r=>ix.reduce((s,i)=>s+w[i][r],0)));return Math.max(...remain.map(j=>[-1,1].reduce((s,b)=>s+dp(ix.filter(i=>signs[i][j]===b),remain.filter(i=>i!==j),k-1),0)));}
const acc={};for(let i=0;i<16;i++){const [A,B,C,D]=signs[i],key=[A,B,A===B?C:D].join();if(!acc[key])acc[key]=[0,0];for(let r=0;r<2;r++)acc[key][r]+=w[i][r];}
return {min:Math.min(...w.flat()),total:w.flat().reduce((v,x)=>v+x,0),fixed:cols.map(j=>dp(ids,cols.filter(y=>y!==j),3)),chosen:Object.values(acc).reduce((s,x)=>s+Math.max(...x),0),adaptive:dp(ids,cols,3)};
}
console.log(run(30,3,3,10,27),run(3,0,0,1,3));
```
