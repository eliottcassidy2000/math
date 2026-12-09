# The 8/9 square-sum ports and a marked lift to the 343-site clock

This extends the [first square-sum port bridge](../../session211/square-sum-port-bridge/PROOF.md), the [15-to-33 relays](five_eleven_fifteen_thirtythree_frobenius_and_relays_20261208.md), and the [56-clock affine realization](trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md). The new connection is a specific reflection quotient at order 15 and its comparison with the six norm fibres, not an automorphism of a square-sum graph on 343 vertices.

## 1. Why 8 and 9 are different endpoint failures

On Z/16 put R(x)=16−x and S(x)=25−x≡9−x. On 1,...,15 the R-edges are exactly the sum-16 matching, with fixed point 8 omitted as a loop. The S-edges are exactly the sum-9 and sum-25 matchings combined; its edge 0–9 is removed with vertex 0. Add the two matchings on Z/16 and they give a single 16-site path, since SR is translation by 9, which is transitive on Z/16, and R has just the two fixed endpoints 0 and 8. Delete 0, and the path is

    8–1–15–10–6–3–13–12–4–5–11–14–2–7–9.

The only additional square-sum edge at this order is 1–3 (sum 4). It cannot be used in a Hamilton path: both incidences at vertex 1 are forced by the leaf 8 and the degree-two vertex 15. Thus 8 has no R-neighbor because it is a fixed point; 9 has no S-neighbor because a different site was deleted. Their sums alone do not express this asymmetry.

At order 16 the new vertex has only the edge 16–9 (sum 25). At 17 the new vertex has only 17–8 (also sum 25). After reducing modulo 8 these are the same unordered pair of phases {0,1}, but their actual endpoints are different lifts. This is a bona fide paired-port picture across three orders.

## 2. The eight-phase quotient and a choice of lifted translation

The translation x→x+8 commutes with both modular reflections on Z/16. Quotient by it. On Z/8 the two reflections are

    R(t)=−t,     S(t)=1−t,     SR(t)=t+1.

Endpoint 8 maps to phase 0 and 9 maps to phase 1. These are neighboring *horizontal* phases. The missing site 0 lies over the same phase as 8, but it is not another vertex of Q15. The quotient is for the modular reflection pair before deleting 0 and before adding the extraneous sum-4 edge, not for the unaltered order-15 graph.

There is a concrete lift of this pair to Z/56: use representatives R(x)=16−x, S(x)=25−x. Then SR is +9. In CRT coordinates (x mod 8,x mod 7) this is

    (t,z)→(t+1,z+2),

so the translation on the seven sheets is nonzero. Using 9−x for S instead yields SR=−7, the same +1 phase rotation mod 8, but no vertical translation. The square-sum path itself mixes sum 9 and sum 25 and does not globally choose one of these lifts. This is the precise lost datum: at fixed +1 downstairs there are seven lifts of a translation to Z/56, one with zero shift and six with shift a generator of Z/7. The product cycle is genuine when the shift is retained, not forced by the endpoint labels alone. This parallels the [mod-49 packet](moore_mod49_square_block_trefoil_pell_20261209.md), where the low-level return also forgets a vertical direction.

## 3. Six clocks match; only three match with the two reflection labels fixed

Take K=F7[sqrt(3)] and ω=2+sqrt(3), of norm 1 and order 8. The cycle model on 343 addresses is F(w,z)=(ωw,z+2) on K×F7; rescale the second coordinate to get the archived +1. The six nonzero norm fibres in K each have eight points, and rotation by ω is transitive on each of them. With the seven-step translation in z they each give one C56. The w=0 axis gives one C7. On any marked nonzero fibre choose w0 and use the explicit intertwiner

    x mod 56 ↦ (w0 ω^x, x mod 7).

It takes +9 to F. For example 8 and 9 give neighboring horizontal phases under it, but the actual step from the representative 8 is to 17, not 9. This is the same distinction the path's two later attachments display.

A stronger check retains both reflection labels. On K×F7 use

    ρ(w,z)=(w^7,2−z),
    σ(w,z)=(ω w^7,4−z).

They are involutions because ω^7=ω^(-1), and σρ=F. If the fibre norm ν is a square in F7*, choose w0∈F7, so ρ acts by t→−t on the eight phases, and σ by t→1−t. The displayed intertwiner then identifies **both** reflections with R,S on Z/56 as well as their product. The three square norm fibres are 1,2,4.

For a nonsquare norm (3,5,6), ρ has no fixed horizontal phase (a Frobenius-fixed point would be in F7 and have square norm). Writing w0^7=w0 ω^c shows its phase reflection is t→c−t with c odd. Then σ has two fixed horizontal phases, and ρ has none. Reversing the phase order and shifting its origin gives a conjugacy after exchanging the reflection labels; on the seven-coordinate the corresponding exchange is z→3−z. But no rotation or other bijection can match both labelled involutions to the original pair, since their fixed-point counts differ. Vertically each reflection has one fixed z, so the obstruction persists on the whole 56-cycle. On the collapsed axis w=0 both reflections have one fixed site. Thus the six C56s are identical as directed rotations but split **three plus three as marked reflection systems**. The forgotten bit is exactly the norm's quadratic character, not an extra graph vertex or a Moore-graph existence claim.

Exact replay enumerated the order-15 square edges and verified the new neighbors at 16 and 17. On K×F7 it found cycle sizes 7,56,56,56,56,56,56. On the six horizontal nonzero fibres it found fixed-point counts (2,0) for ρ,σ at norms 1,2,4 and (0,2) at norms 3,5,6.
