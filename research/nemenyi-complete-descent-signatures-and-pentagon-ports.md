# The Neményi archive gives eleven exact descent profiles, not a five-cycle analogy

The [local five-parameter net](https://github.com/eliottcassidy2000/math/blob/10973fb08c3dbaaa648d872653eb1ab495f563a1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md), [Neményi–Mac Lane period transport](https://github.com/eliottcassidy2000/math/blob/d2e9a3d16322a92b20925a93ad63de4401e46233/research/nemenyi-mac-lane-global-pressure-monodromy.md), and [three displacement descent tests](https://github.com/eliottcassidy2000/math/blob/9317bf96866c71214e4629f78230f3f4ec2e1e6c/research/nemenyi-pressure-rotation-displacement-three-descent-tests.md) together imply a complete classification that none of their individual ranks gives. Assume trivial chart multiplier, and retain the constitutive setting of the latter note (α,β>0). Count dimensions of the original five-dimensional stress parameter space, not rigid-motion parameters of the displacement. Write (P,R,U) for dimensions of global stress, stress with global rotation, and stress admitting global displacement.

**The complete list is**

    (5,5,5), (5,5,4),
    (5,4,2), (4,4,2),
    (4,3,2), (4,3,1), (3,3,2), (3,3,1),
    (4,2,1), (3,2,1), (2,2,1).

In particular **three is never the global displacement dimension** in this model, although it is a possible dimension at two earlier stages. The pressure anchor survives every test. This is a statement about the old analytic model, not the unpublished absolute shtuka, nor an identification of the two new program names.

## 1. Keep the three periods on the same named loop

Write J=∮h dz, I=∮zh dz, K=∮z²h dz as vectors indexed by a chosen bank of loops. Use parameters a,c∈R, b∈C, plus the trace anchor. The archived conditions are

    pressure: Re(a I + conj(b) J)=0;
    rotation:     a I + conj(b) J =0;
    translation after rotation:
        λ (a K + conj(b) I) + μ (conj(b) conj(I) + c conj(J)) =0,

where λ=(2α+β)/2>μ=β/2>0. These use the same named coordinates; permuting the period lists independently destroys the contraction, just as the older [registered tournament tilings](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) require APB rather than AB if the middle ports were shuffled.

### Case J=0

If I=0, the first two tests impose nothing, and translation requires aK=0. This gives (5,5,5) or (5,5,4). If I≠0, rotation forces a=0; pressure alone forces a=0 iff Re I≠0. The translation coefficient of conj(b) is λI+μ conj(I), which cannot be zero for nonzero I since λ>μ. Thus translation additionally forces b=0, giving (5,4,2) or (4,4,2).

### Case J≠0, I=tJ for some complex t

Rotation forces conj(b)=−at. Its dimension is three. The pressure rank is ε=rank_R(Re J, Im J), either one or two, so P=5−ε. Substitute into translation:

    a[λ(K−t²J)−μ|t|² conj(J)] + μ c conj(J) =0.

The c column is nonzero. The a,c test has real rank one iff K−t²J is a **real** multiple of conj(J), otherwise rank two. This produces the four signatures with R=3. The complete cross-loop registration is essential in this rank-one criterion: being proportional in each row with unrelated proportionality constants does not suffice.

### Case J≠0, I not proportional to J

Rotation forces a=b=0 and translation then forces c=0. So R=2 and U=1. Pressure rank can be one, two, or three. Example pairs (J,I) realizing those ranks are ((1,0),(0,i)), ((1,i),(0,1)), and ((1,i,0),(0,0,1)). This gives the last three signatures.

All prescribed finite period tuples are realizable on an appropriate punctured plane. At each puncture z₀ add β/(z−z₀)+α/(z−z₀)²+γ/(z−z₀)³ to h: the residues of h, zh, z²h are triangular linear functions of β,α,γ with diagonal one. Divide the desired periods by 2πi, then solve. Remove any zeros of the resulting nonzero rational h; those extra punctures introduce no periods. The all-zero case can use h constant.

## 2. At most three named loops certify the whole profile

This is stronger than “three rows span the pressure matrix.” From a given generator bank one can select at most three actual generators that cut out *all three* spaces simultaneously.

- If J=0, one suitable nonzero row suffices: for I≠0 take Re I≠0 when available, otherwise any nonzero I; for I=0 take a nonzero K if present.
- If I=tJ, start with one or two J rows supporting the full real rank of (Re J,Im J). That includes a nonzero J and gives full rotation. If translation rank two has not appeared, one additional row raises it.
- If I is not proportional to J, start with pressure-basis rows, taking one where J≠0. If pressure rank is three, those rows already force nonproportionality: proportional I would put Re I in the real span of Re J,Im J. Otherwise there are at most two initial rows, and at most one extra with I−tJ≠0 is required.

Three separate named reads can be forced even when the pressure rank is only two. Put J=(1,i,0), I=0 and K=(0,0,1). Read the first and second loops to get the full real pressure rank. Read the third to get the translation rank. Any pair of loops loses one of those requirements. This is a tiny exact instance of a marked observation budget, not a claim that every net needs three holes or that all loop bases use the same names.

## 3. What the pentagon and tournament analogies actually transfer

The old [Mac Lane test](https://github.com/eliottcassidy2000/math/blob/f76a87ea0ae01d9e5b5848f741edacedbc016d80/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) is rebracketing *one ordered product*: a graph-span composite retains the same compatible intermediate readings under all five parentheses. It does not equate two different loops, swap loop names, or force any of the three periods to vanish. The three signature reductions above are successively stricter observers of an already coherent transport. That is the concrete distinction between the ordered braid strand and the arithmetic tensor strand of the archive.

In a tournament of chart overlaps, use actual arc transports and test the returned state on selected loops; for invertible arcs a reversed traversal carries the inverse. With trivial scale multiplier, the three period components add along a loop. The three-loop example can therefore be placed on three named fundamental loops of the overlap graph without changing their incidence graph under relabeling. If only two rows are recorded, the tensor contraction misses either a real pressure direction or a translation direction. Counting available directed triangles or seeing a five-cycle cannot recover the missing registered period. The [shared-index return calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f222fa7f2f5dea1f2421b9ea495b7de2e7944a41/research/braided-glyph-shared-index-tensor-holonomy-and-precision.md) is the finite counterpart: a returned tensor samples actual loop transports, but associativity of the contraction is not the assertion that the transport returns.

The [September Collatz carry-pentagon](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) keeps the carry when composing paths; the [December golden/Petersen integral pentagon](https://github.com/eliottcassidy2000/math/blob/6382a7fe948d25449484da66563489f8193bf522/05-knowledge/results/golden_petersen_nemenyi_integral_pentagon_20261209.md) keeps an integral extension before diagonalizing; and the [ragged marked overlap barcode](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ce575dd92588a1f9838f28d677d2cc871844b231/research/project03-ragged-overlap-persistence-barcode.md) keeps the comparison basis in addition to the torsion factors. All three are exact analogues of a different part of the bookkeeping. None makes the geometric periods into arithmetic Frobenius by itself.
