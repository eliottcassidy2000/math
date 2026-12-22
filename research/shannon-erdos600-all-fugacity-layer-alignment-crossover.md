# All-fugacity phase diagram for the four named #600 layer alignments

22 Dec 2026. Extends [our critical-fugacity four-chart law](https://github.com/eliottcassidy2000/math/blob/331e964ad2f9c6de8478ee820ad611654f87e92d/research/shannon-erdos600-layer-alignment-full-forest-three-overlap-scales.md), [Hardy's all-fugacity canonical overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1797949268201479), [Neményi's radial/standard deletion proof](https://github.com/eliottcassidy2000/math/blob/2ccba7bcc8f1e16ecc02b20e9b441addca69fbef/research/nemenyi-erdos600-full-forest-intersection-overlap-sharp-deletion-constant.md), and [Parmenides's all-scale partition ratio](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md). Restricted sparse-host #600, labeled full forests only.

Let A,B be the two retirement boards; C is the common graph for flags (0,0) or (1,1), E the one for (1,0), D for (0,1). Put c=z/j, lambda=j/2^j, q=2^-j. Then along EVERY sequence z=z_j>0 as j->infinity:
```
overlap_C ~ exp[-5/(1+c)] * (1+z)/(j+1+z) *
            ((1+c)/(2+c))^2 * (z+lambda)/(z+3lambda),
overlap_E ~ exp[-6/(1+c)] * ((1+c)/(2+c))^2 * (z+q)/(z+3lambda),
overlap_D ~ exp[-8/(1+c)] * z²(z+2)/[(2j+z)²(z+3lambda)].
```
The first is Hardy's previously established canonical formula. The other two are new. In particular E and C exchange their ordering on the smaller mass scale q, *not* the old soft scale lambda:
```
z/q -> t in [0,infinity):  overlap_E/overlap_C -> (t+1)/e.
```
Thus any fixed t<e-1 gives E strictly less overlap than C, any fixed t>e-1 gives E more overlap. For z/q->infinity, E gives more overlap for all sufficiently large j along every such sequence. Consequently all equality points of E and C are confined asymptotically to z~(e-1)2^-j, with at least one equality point for large j. We do not assert finite-j uniqueness within that narrow window. D is always a strict subgraph of both common graphs, so its overlap is strictly smaller at every z>0 and j>=1; its tree-limit overlap is zero because D is disconnected.

## 1. Uniform singleton resolvents
In the notation of the critical-chart proof, the singleton-level resolvent on a punctured (j+1)-cube has r=(j+1)/[(2^(j+1)-1)z]+O(1/(j+z)) on the radial vector, and standard eigenvalue s=(1+o(1))/(j+z), uniformly in z>0. For P_j square K2, the layer-specific singleton port r=j/[2(2^j-1)z]+O(1/(j+z)), with the same s law. The same standard estimate holds with extra bounded port diagonal potentials. These follow from the localized fourth moment proof already given: outside the constant direction the spectral tail lambda<j/2 is O(j^-2), with lambda>=1; multiplying reciprocal by j+z costs at most j+1 on the tail, uniformly in z. On lambda>=j/2 the relative error is <=2|lambda-j|/j with expectation O(j^-1/2). The zero-mode weights are exact in the two pure shore matrices. Therefore (1+2s)^j is asymptotic to exp[2/(1+c)] uniformly, and likewise (1+s)^j to exp[1/(1+c)].

## 2. E: keep both stars, delete ordinary matching
Use exact formula from the preceding chart proof:
Z_E/Z_B=[1+2(r+j s)/(j+1)]/[(1+2r)(1+2s)^j].
Substitute the uniform estimates. In numerator the term 2/[(2^(j+1)-1)z] is asymptotic to q/z, and in denominator (1+2r) to 1+lambda/z; all replacement relative errors are o(1) even if z->0. Thus Z_E/Z_B~exp[-2/(1+c)](z+q)/(z+lambda). Divide by Z_A/Z_B, whose uniform equivalent from the existing crossover is exp[4/(1+c)]*((2+c)/(1+c))^2*(z+3lambda)/(z+lambda). This yields E's displayed formula.

## 3. D: disconnect both shores and the exceptional pair
Write D=D0 disjoint K2, C0 with the ordinary layer-zero singleton matching restored but not exceptional vertices. Previous exact formulas:
Z_C0/Z_D0=(1+2r)(1+2s)^(j-1)
Z_B/Z_C0=product_(delta=0,2) (j+delta+z)(1+s_delta)^(j-1)
    *[1+(delta+z)r_delta/(j+delta+z)].
The first is asymptotic to exp[2/(1+c)](z+lambda)/z using the second pure shore resolvent. In the second the even radial term tends to 1 uniformly since z r_0<=1. For the odd radial term r_2<=min(1/z,3/2): the energy of the odd operator contains ||v_1-v_0||²+2||D_0 v_0||², which is at least (2/3)||D_1 v_1||² on the corresponding paired singleton ports by completing the square. The inverse energy for their unit radial vector is therefore <=3/2. This bounds the odd radial correction by O(1/j) uniformly, using 3/2 for z<=1 and 1/z otherwise. The two standard factors each tend to exp[1/(1+c)]. Since Z_D=z(z+2) Z_D0 exactly, dividing by the partition crossover gives
Z_D/Z_A~exp[-8/(1+c)] z²(z+2) / [(j+z)(j+z+2)(z+3lambda)] * ((1+c)/(2+c))².
Simplify the product using (j+z)(j+z+2)~j²(1+c)² uniformly; this gives D's formula.

## 4. C/E alignment crossover
Their ratio is asymptotic to
```
exp[-1/(1+c)] * (j+1+z)/(1+z) * (z+q)/(z+lambda).
```
At z/q->t finite this tends to (t+1)/e as claimed. For z/q->infinity with z=o(j), the ratio diverges: if z<=1, (j+1+z)/(1+z) is of order j and j(z+q)/(z+jq) tends to infinity; if z>1, the second factor (z+q)/(z+lambda) tends to 1, and (j+1+z)/(1+z) diverges. For z/j->c0 in (0,infinity), the ratio tends to (1+1/c0)exp[-1/(1+c0)]>1 by log(1+x)>x/(1+x) for x>0. Only z/j->infinity has ratio tending to 1 and demands a sharper sign.

For this last case expand log det(L+zI) after extracting n log z. C and E delete j edges apiece from B and therefore have the same first trace. B is (j+1)-regular. Star deletion C lowers the squared-degree sum by (j+1)^2-1+j[(j+1)^2-j²]=3j²+3j. Matching deletion E lowers it by 2j[(j+1)^2-j²]=4j²+2j. The trace of L² adds 2|edges| to that squared-degree sum, so tr(L_C²)-tr(L_E²)=j²-j. All higher power differences are bounded in absolute value by k||L_C-L_E||_1(2j+2)^(k-1), by telescoping powers; the trace norm difference is <=4j. The log determinant expansion gives
log(Z_E/Z_C)=(j²-j)/(2z²)+O(j³/z³)>0 for z/j->infinity. This proves the eventual sign also in the last regime. A subsequence argument completes the stated all-sequence sign confinement; continuity in z and opposite strict signs on either side of e-1 show at least one crossing.

D is literally contained in both C and E with additional edges present in each, so the determinant inequality is strict at positive z. More strongly, all three overlaps are strictly increasing in scalar fugacity (determinant lemma with fixed deleted edge matrix, monotone resolvent). D has disconnected common support, hence full spanning tree distributions have disjoint support for this alignment.

## Three old routes
- [June Erdős 592 three-axis tree/grid and bi-dyadic seam](https://github.com/eliottcassidy2000/math/commit/6d98da8e6f05c7e251d969e03e842274141cedbe) distinguishes two nested dyadic scales; here q and jq genuinely govern different switching events.
- [March forward-arc coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511) illustrates subtracting shared lower moments to expose the first deciding one; our large-z crossover sign is a second moment after cancellation of the first.
- [September two-place Collatz crossing clocks](https://github.com/eliottcassidy2000/math/commit/c647f499b57cd2f7aab98916c2c28bee7faec24e) retains the physical crossing parameter rather than replacing it by a coarse eventual phase. Here the q scale was entirely hidden by the canonical soft-root analysis.

This is the complete leading all-fugacity phase comparison within the four specified charts, not an optimization over arbitrary relabelings or an unrestricted graph extremal result.
