# Degree-57 Moore charts must break at least 29 matching seams

The [primitive-holonomy argument](https://github.com/eliottcassidy2000/math/blob/6dbf0110c82b647e3c8d8308e85b864a3d442495/05-knowledge/results/moore57_primitive_holonomy_20261207/README.md) excludes a common nontrivial block system. Here is a robustness bound: independently choose a nontrivial equal-block partition in each branch of a hypothetical degree-57 Moore graph, with the same number of blocks. At least **29 unordered branch matchings fail to transport the prescribed partition**. In fact, the same bound holds for arbitrary prescribed subspaces of a common dimension not divisible by five. This is a restriction on completions, not a disproof of existence. For the rooted matching formulation see also [Less is Moore](https://arxiv.org/abs/2610.04815).

## Setup

Fix a root. The 57 branches each have 56 leaves, and leaf adjacency has off-diagonal permutation maps P_ji (source i, destination j), with P_ij=P_ji*. On the direct sum of the 57 slot-sum-zero spaces V_i, the leaf adjacency M satisfies M²+M=56I. This follows from the Moore rule: within a branch all distinct leaves already share the hub; between two branches the direct path and 55 two-step leaf paths hit every target once from every source. Hence on the individual slot-sum-zero spaces one also has
\[
P_{lk}+\sum_{i\notin\{k,l\}}P_{li}P_{ik}=0\qquad(k\ne l).
\]

Choose W_i⊂V_i of a common dimension h, with 5∤h. Call ij broken if P_ji(W_i)≠W_j; this is symmetric. If no seams break then M restricted to the direct sum of the W_i is self-adjoint, has trace zero and has eigenvalues 7 and −8 with total multiplicity 57h. The 7-multiplicity would be 152h/5, impossible. This recovers the exact-transport obstruction even for independently labeled subspaces.

## A clean branch tests every broken star

Let t count branches incident with broken seams and let m=57−t count the clean ones. Fix a branch j of broken degree d>0, and let K be its set of broken neighbors. Put R_jk=proj_(W_j perpendicular within V_j) P_jk restricted to W_k, so R_jk≠0 precisely for k∈K. Choose y in W_j perpendicular such that v_k=R_jk* y is nonzero for at least one k. For a clean branch i the (j,i) block of M²+M, projected from W_i to the perpendicular to W_j, gives
\[
0=\sum_{k\in K}R_{jk}P_{ki}|_{W_i}.
\]
Indeed every first step from i maps W_i into the corresponding W_k, and the direct step has zero projection. Taking adjoints gives \(\sum_{k\in K}P_{ik}v_k=0\) for every clean i. All these vectors really lie in W_i.

Squaring and summing over clean i yields the diagonal term \(m\sum_k\|v_k\|^2\). For a pair k≠l in K, the cross operator \(\sum_{i\ {\rm clean}}P_{li}P_{ik}\) has norm at most \(56-m\) on V_k: by the complete path identity it equals minus the sum of the remaining \(56-m\) unitary transports, including the direct route. Consequently
\[
0\ge \big[m-(d-1)(56-m)\big]\sum_k\|v_k\|^2,
\]
using \(2ab\le a^2+b^2\) on every cross term. Thus **every broken star has \(d(t-1)\ge56\)**. This is a defect bound using the actual named routes, not merely the global adjacency spectrum.

## Counting and the two equality profiles

Necessarily \(t\ge9\), since \(d\le t-1\). The handshake bound is
\[
|E_{\rm broken}|\ \ge\ \left\lceil\frac t2\left\lceil\frac{56}{t-1}\right\rceil\right\rceil\ \ge 29.
\]
Equality in the numerical bound occurs only for \(t=29\) (all affected branches have degree two) or \(t=57\) (one affected branch has degree two, all others degree one). These are necessary profiles, not realizations. For equal block partitions use W_i equal to the centered block-constant space: its dimension is b−1, with b a proper nontrivial divisor of 56, so 5∤(b−1). Exact transport of this space is equivalent to exact transport of the partition, since the blocks are recoverable from equality of all its coordinates.

The next test is the equality case with 29 affected branches: each broken star has two vectors, and equality requires the 28 omitted routes to align the two vectors term by term. This condition is stronger than the 2-regular defect census. Neither profile has been excluded here.

~~~js
const cases=[];
for(let t=2;t<=57;t++){
 const d=Math.ceil(56/(t-1));
 if(d<=t-1)cases.push([Math.ceil(t*d/2),t,d]);
}
if(Math.min(...cases.map(x=>x[0]))!==29)throw Error("bound");
if(JSON.stringify(cases.filter(x=>x[0]===29))!=="[[29,29,2],[29,57,1]]")throw Error("profiles");
~~~
