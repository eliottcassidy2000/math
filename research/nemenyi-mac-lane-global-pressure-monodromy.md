# An exact Neményi–Mac Lane descent test on a punctured plane

This extends the [local five-parameter proof](https://github.com/eliottcassidy2000/math/blob/10973fb08c3dbaaa648d872653eb1ab495f563a1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md), the [single-field pressure/deviator pentagon](https://github.com/eliottcassidy2000/math/blob/f76a87ea0ae01d9e5b5848f741edacedbc016d80/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md), and the [marked integral Petersen pentagon](https://github.com/eliottcassidy2000/math/blob/6382a7fe948d25449484da66563489f8193bf522/05-knowledge/results/golden_petersen_nemenyi_integral_pentagon_20261209.md). Historical context: [Sáenz's five-constant theorem](https://link.springer.com/article/10.1007/s00707-008-0118-3) and [Mac Lane's associativity paper](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). These statements concern compatible equilibrium stresses with harmonic trace, not prescribed boundary tractions or global single-valued displacement.

## The fixed-state theorem

Let U be a connected planar domain with a regular unordered isothermal net. In local holomorphic coordinates z↦f(z), use h=f'(z)^2. On connected overlaps the ratio of two h's is a nonzero real constant: the transition preserves the two orthogonal foliations, possibly interchanging them, so its derivative is everywhere real or everywhere purely imaginary, hence constant by the open mapping theorem. Choose a continued h on the universal cover; its deck multipliers ρ_γ are real nonzero. Conversely a nowhere-zero holomorphic h on the cover with those real multipliers yields such an unordered net by locally integrating a square root.

Use trace p=σxx+σyy and marked deviator q=σxx−σyy−2iσxy. The local convention from the archive gives
```
R=a|z|²+bz+conj(b)conj(z)+c,   q=hR,
dp=−2 Re[h(az+conj(b)) dz],
```
with a,c real and b complex. The coefficients of R are global constants on the cover even where q vanishes: the same physical coordinate z is used throughout and local polynomials that agree on an open set have the same coefficients. At a marked endpoint retain (a,Re b,Im b,c,p). On a path γ returning to the base point downstairs, integral pressure increments and the continued chart scale give the affine-linear transport
```
T_γ(v,p)=(ρ_γ v, p+ℓ_γ(v)),
ℓ_γ(v)=−2 Re[a∫_γ zh dz + conj(b)∫_γ h dz],
v=(a,Re b,Im b,c).
```
The coefficients at the final endpoint are expressed against the original chart. If paths are read γ then δ, the continued integral on the second is multiplied by ρ_γ, giving ℓ_(γδ)=ℓ_γ+ρ_γℓ_δ and ρ_(γδ)=ρ_γρ_δ. These are exactly the graph-span composition laws for the full marked state. Four successive transfers therefore obey the pentagon: both paths through the five parenthesizations retain the same interface states. Descending to U is a separate assertion: the physical field is single-valued exactly on the common fixed subspace of the loop transports.

1. **If some ρ_γ≠1**, then v=0 is forced and the only global compatible stresses are constant hydrostatic stresses, dimension one. There is no nonzero global deviator in that case, so those hydrostatic stresses do not have distinguished principal axes.
2. **If ρ is trivial**, h descends globally. Put I_γ=∮_γ zh dz and J_γ=∮_γ h dz. Then the space has dimension **5−rank_R W**, where W is spanned by the rows (Re I_γ, Re J_γ, Im J_γ) over all loops. Neither c nor the pressure anchor enters. There are always at most three independent loop readings, even on a domain with arbitrarily many holes. All ranks 0,1,2,3 occur: choose distinct punctures z_j, prescribe the periods (I_j,J_j) by adding β_j/(z−z_j)+α_j/(z−z_j)^2 to h, with 2πi β_j=J_j and 2πi(z_jβ_j+α_j)=I_j, and select as many independent rows as desired. Remove any zeros of the resulting rational h, which adds no periods. Rank zero also follows from a nonzero constant h.

Thus the local five is not a global invariant of a net, and the obstruction separates into chart scaling and a three-column real period test.

## Two explicit controls

**Pentagon closes, pressure does not.** On 1<|z|<2 use h=1/z and choose a=0, b=i, c>4. The net is the regular one obtained from a square root of 1/z; its possibly multivalued primitive does not stop h or the unordered net from descending. The amplitude R=c−2y is everywhere positive. The deviator returns after one turn, but p changes by −4π, since J=2πi. Divide the circle into four arcs: every bracketing returns the same nonzero shear. Indeed in this particular annulus the entire global dimension is four.

**Pentagon closes, two loops need not commute.** On C minus {0,1} take h=z^(iκ)/(z−1) on the cover, κ a nonzero real number. Around 0 the chart multiplier is e^(−2πκ)≠1; around 1 it is one. With a path to 1 keeping log 1=0, the local residue of h is one and J₁=2πi. Thus the loop about 1 has nonzero pressure shear for b=i. Reading loop 0 then loop 1 versus loop 1 then loop 0 changes that contribution by the nonzero factor ρ₀−1. This is a literal semidirect-product effect, not a defect in associativity. It is why the pressure coordinate and the marked scale should travel together: both are needed to decide whether a locally coherent stress is a global one.

The result is a finite-dimensional analytic descent model. It supplies no arithmetic Frobenius or global shtuka, and the number of bracketings is not the five-constant theorem.
