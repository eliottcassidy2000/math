# Odd-cycle punctured window: maximal-run rigidity and strict next-gap tax

For odd q>=3 put L=q-1 even. On doubled circle labels the shortest nonzero modular alias has the punctured window condition

    y_i = sum_{t=0}^{L-1} (w_(i+t)+w_(i+t+q)) >= D.

Here all w are nonnegative integers, D odd. Let s_i=w_i+w_(i+q), e_i=y_i-D. On a run of y_i=D, the s tape is L-periodic with period sum D. The independent sharp maximum run length is T=q(D+1). We classify the saturated runs and prove a stronger lower bound off the special congruence D=-1 mod L.

Write D=Lk+r, 1<=r<=L-1 odd. Call parity with smaller s-period mass weak, the other strong.

## 1. Unique phase at full saturation, exactly two at near-saturation

If y_0,...,y_(T-1) all equal D, then necessarily the period of s beginning at 0 is

    (k+1 repeated r times, k repeated L-r times).

If only T-1 consecutive windows are tight, its period must be this same word OR its one-step cyclic rotation with the higher block beginning at L-1. These are necessary phase classifications; a noised boundary can still restrict individual w.

Proof. For any starting phase j in 0..L-1, an odd number t of consecutive q-step s observations has nonnegative alternating sum, because it equals w_j+w_(j+t q) by telescoping. q=1 mod L, so these are ordinary alternating phase sums. Both run lengths considered supply all D-term alternating sums at every phase. Sum these over weak starting phases, with weak mass A and strong mass B. The sum is (D+1)A/2-(D-1)B/2=D(1-(B-A))/2. All terms nonnegative, B-A positive odd, hence B-A=1 and every weak D-term alternating sum is ZERO. Consequently w_j=0 on each weak start. Two q steps give s_(j+1)-s_j>=0 for every weak j.

Since D=Lk+r, each weak r-term alternating sum equals k (subtract k alternating whole periods with sum -1). Comparing starts j and j+2 gives

    s_(j+1)-s_j = s_(j+r)-s_(j+r+1).

The left is nonnegative. When the D+2-term alternating sum is available, its extra two terms imply the right is nonpositive. Thus both sides vanish, except at weak starts where the final two observations are unavailable.

At T tight windows the s-strip ends at q(D+1)+L-2, so every start j<=L-2 has the D+2 observations, only j=L-1 may fail. Since total weak-to-next-strong increments sum to B-A=1, the exceptional phase is weak and all jumps vanish except a rise of one at j+1=0 and a fall of one at j+r+1=r. This is exactly the stated word. At T-1 the last two starts j=L-2,L-1 are unavailable, precisely one weak; rise starts at L-1 or 0 respectively. This proves both claims. The earlier universal tight-run bound also follows: T+1 tight windows would make every D+2 alternating sum available, forcing B-A=0, contradiction.

## 2. Next-gap tax outside r=L-1

Suppose r<=L-3, so q>=5. A run of T or T-1 tight windows followed by a single unit slack and then another tight run forces that NEXT run to have length at most qLk. In particular two near-maximal runs cannot succeed each other across one unit slack.

Proof. A slack y_t=D+1 between tight positions changes the extended periodic s phase by +1 at old phase t-1 and -1 at old phase t, as follows from s_(i+L)-s_i=e_(i+1)-e_i. Beyond the slack the new phase starts at t+1. For t=T, old raised block starts0, t=r+1 mod L; its -1 is at old phase r+1, initially k, and new start t+1 is phase r+2. For t=T-1, old raised block starts either 0 or L-1; t=r mod L; its -1 is at old phase r, initially k, and next start is r+1. In each of these three cases the new s period has s_(L-1)=k-1, its weak parity is odd, and its strong-minus-weak mass is positive (either 1 or 3). If k=0 the new value is negative, so the hypothesized unit slack followed by tightness is itself impossible. For k>=1 use q-step recurrence starting at j=L-1 in the new strip. After Lk steps (even), w_(j+qLk)-w_j = k times strong-minus-weak mass >=k. A next run of qLk+1 or longer would supply s at j+qLk, of value k-1, so it would force w_(j+qLk)<=k-1, contradiction.

## 3. Strict density improvement

For a cyclic feasible tape of n sites put S=sum e_i, and K=#positive slacks. The identity 2L sum w = Dn+S is exact. Let P=T+1. Every gap between positive-slack locations is <=P, so the standard bound is S/n>=1/P. Away from r=L-1 we can improve it to

    S/n >= 1/(P-2) = 1/(q(D+1)-1).

Indeed write gap deficits P-g. Every gap of deficit 0 or 1 has a near-maximal run. If the ending slack is exactly one, the next gap has length <=qLk+1 by section 2, deficit >=q(r+1)>=10. These ordered gap pairs are disjoint: their second members are not near-maximal. Thus each such pair has deficit sum >=4. All remaining gaps except near-maximal ones ending at a slack >=2 have deficit >=2. With H the number of slacks >=2, total deficit >=2K-2H. Therefore n<=K(P-2)+2H<=S(P-2), using S>=K+H and P-2>=2. This includes cyclic wrap and finite seam effects.

Consequently the asymptotic unknown-offset odd-cycle density at q>=5, D odd with r<=L-3 is at least

    D/(2L) + 1/[2L(q(D+1)-1)].

The bound is strictly stronger than the maximal-run estimate, but is not claimed sharp. For r=L-1 it is inapplicable, in agreement with the independent exact one-slack construction of period q(D+1)+1. The no-wrap remaining offset classes cannot invalidate this lower bound because the shortest alias already forces y>=D.

## Replays and historical mechanisms

Exhaustive compositions of D into L entries, followed by independent q-chain feasibility: 24 cases q=3,5,7,9, D=1,3,...,11, 55,918 phase words. For each q-residue chain, maximize nonnegative recurrence length over integer start 0..s_j. All maxima q(D+1), unique phase as predicted. In the next-profile three-case transition, the displayed inequality is an exact bound independent of the recurrence search.

- [89/-11 Golay alias versus prime checks](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md): bound an actual named residual instead of treating a period alias as an equality.
- [Cubic norm/discriminant slice](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md): a coordinate restriction preserves only a specified arithmetic slice; here r=L-1 is exactly the preserved one-slack phase.
- [Height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md): integrality makes weak and strong sums differ by at least one; the exact alternating sum converts that into a forced length loss, not a heuristic drift.

This strengthens the peer punctured-window bound, independent of actual prime adjacency, and distinguishes individual tight-run capacity from sustainable global throughput.
