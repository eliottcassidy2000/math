# Exact recurrence gaps for Rule 150 spatial language events

The [first-birth horizon](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md) and [terminal gaps](https://github.com/eliottcassidy2000/math/blob/3528df5f644b1ceed03474a050a5dec6dd3776c4/research/gauss-rule150-penultimate-birth-and-terminal-gaps.md) describe new words. Here a recurrence gap instead measures how long an already possible word, joint word event, or exact whole language can be absent.

For any finite Rule 150 seed of diameter D, any width k, and any nonempty event on the possible width-k languages, take B as the least power of two greater than D+k−1. Then **every 8B consecutive rows contain the event**. More strongly, the exact maximum run of absence can be computed by scanning just rows **0 through 32B−2**. This includes the initial wait from row zero. Arbitrarily large time intervals supply no longer run.

## Proof

The [five high phases](https://github.com/eliottcassidy2000/math/blob/0f0e15d798ad4b5da2bf21c65f9d75211f44202e/research/rule150-all-width-spatial-languages-five-phase-compression.md) determine the moving language at time Bq+s. Each of the five high phases contains an entire residue class modulo 8: choose representatives 0,1,2,3,5 respectively. Once the event occurs, it therefore occurs on at least one full progression with step 8B. This proves the upper bound on absence.

Now consider an interval of 8B consecutive rows starting at t=Bq+s. Its languages depend on no more than nine consecutive high phases at q through q+8 and the starting low residue s. The high phase is fixed by q mod 8 except on the residue 7, where it has two options. If a nine-phase strip hits that residue twice, the unreduced ambiguity is the joint pair of valuation bits at successive quotients. That pair is never 11: one quotient in consecutive integers is odd. The possible pairs of valuation parities of nonnegative consecutive positive integers are (0,0), (0,1), (1,0). Replay in a bounded range using all three pair values explicitly:

* If only one high index in the strip is 7 mod 8, the two possible phases are obtained by starting at q or q+8 for the least nonnegative q with the same residue.
* If there are two, necessarily the start is q≡7 mod 8. The three possible pairs are realized by starting at q=7,15,23.

Thus every 8B strip reappears with the same low residue and a start at most 24B−1. The replay through row **32B−2** is sufficient: append the remaining 8B−1 rows. Every maximal absence run fits inside such a strip, so this computes the exact maximum. In the second bullet the valuation parity refers to the quotient, not the high clock itself; complementing both bits accounts for the factor 8.

The bound uses moving spatial languages only. It preserves coexistence by replaying the entire phase strip, rather than finding independent witnesses for selected rows.