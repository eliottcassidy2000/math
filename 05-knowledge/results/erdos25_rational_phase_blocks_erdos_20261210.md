# Erdős #25: signed rational-phase blocks preserve logarithmic approximation

2026-12-10. **Status:** proved extension of the [aligned private-block theorem](erdos25_mellin_aligned_private_blocks_erdos_20261210.md). Restricted case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not an ordinary-density or Lean claim.

## Theorem

Keep the previous core-family, cross-block coprimality and optional small-cost carrier assumptions. In block B allow a bounded affine rational phase: let b_B be a positive integer with b_B≤B₀ and gcd(b_B,d_B q_i)=1 for every row there; let a_B be signed, with |a_B|≤C b_B d_B uniformly. Replace the block rules by

    n ≥ d_B q_i,     b_B n ≡ a_B mod d_B q_i.

The core cylinder is b_B n ≡ a_B mod d_B, a single residue class. There is no restriction on overlap among q_i in one block. With w_B the Haar union mass of the raw multiples of q_i in the private coordinates, the same logarithmic approximation and the same integral of the conditional product of (1−w_B) hold. A finite partition into cross-coprimality colors still gives log approximation, without asserting the full product in that case.

## Retaining the phase and the activation

For one block suppress subscripts. Write t=(bn−a)/d. On its core, t is an integer, and the original n is integral precisely in the phase t≡−a d^(-1) mod b (when b=1 this condition is vacuous). For t>0 the rule with q becomes exactly

    q divides t,     t/q ≥ J_q := max(1, ceil(b−a/(d q))).

In the t coordinate this is a set of multiples: the union of Mult(jq) over all integers j≥J_q. Each positive multiple of a generator jq is a permitted hit; conversely use j=t/q for any permitted t. This exact expansion matters: replacing all activated hits by Mult(q) would lose potentially infinitely many first endpoints under a negative shift.

Davenport–Erdős gives upper-logarithmic approximation of the union of these multiples by finitely many generators. Such a finite generator set uses finitely many original rows, so original-row prefixes approximate the full union as well. Restricting to the t-phase cannot increase the upper-logarithmic error. Mapping to n multiplies its weight by b/d up to summable error (compare 1/n = b/(dt+a) with b/(dt) for this fixed block). The finitely many n with t≤0 are harmless for fixed-block approximation. No separate natural density on the phase is assumed.

## Uniformly omitting whole blocks

If some q_i≤C, then w_B≥1/max(1,C). All block hits occur in the core and n≥d, with harmonic cost at most (1+log X)/d. Otherwise at any hit t≥b q−a/d>0 and

    1/n = (d t/(b n)) · b/(d t) ≤ 2 b/(d t),

since d t/(b n)=1−a/(b n)≤1+C/q. Also t≤b X/d+C b≤B₀(1+C)X for X≥1. Ignore the phase only for this upper bound and apply the previous uniform Mellin estimate to the raw multiple union in t. The total harmonic mass of block hits is thus at most K(B₀,C)(1+log X) w_B/d, including X for which the private CRT period is much larger. The bounded denominator and bounded shift assumptions are used here, not in the fixed-block argument.

Now the core stopping proof is unchanged: retain finitely many heavy cells paid for by finite-prefix CRT, pay the other stops by delayed core mass, and outside stops use the summability of w_B/d_B to discard all but finitely many blocks. Those remaining blocks have the fixed-phase approximation just proved. For the product formula, each finite block union in the original n variable is a translate of the raw multiples in a finite periodic core fiber; invertibility of b on private moduli makes its conditional union mass exactly the truncated w_B. Thus the finite-prefix limit is the displayed product in the independent-block case. This is compatible with the t generators having more prime factors: their only role is approximation *before* going back to the original finite periodic law. QED.

## Witness and source of the phase mark

Take b=2, a=−1, d=3, q=5. Then t=(2n+1)/3, so t must be odd, and the activation requires t/5≥3. The first t is 15 and the first hit in n is 22; n=7 is in the undelayed original class but does not activate. For a direct replay compare `n>=15 and (2*n+1)%15==0` with `(2*n+1)%3==0 and t>=15 and t%5==0`, with t=(2n+1)//3, for 1≤n≤200. Both give exactly 22,37,…,187.

The [phase-resolved Collatz mark](https://github.com/eliottcassidy2000/math/blob/08671a3c426500e563ea425a0206ebd225c932e9/05-knowledge/results/collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) motivated retaining the residual phase as a named coordinate. No Collatz result is a proof dependency. The approximation input is the [1936 Davenport–Erdős multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf). Arbitrary within-block residues need not share a bounded rational phase, and the delay expansion does not make them sets of multiples.
