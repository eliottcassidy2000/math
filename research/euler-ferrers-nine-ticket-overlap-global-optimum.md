# Global rounding optimum for three panels and nine tickets at r=1/8

[The exact carry comparison](https://github.com/eliottcassidy2000/math/blob/76e2472783c67c6b1011c0fbc7fdb9c8d880f987/research/gilbreath-ferrers-overlapping-ticket-carry-counterexample.md) shows (2,3,4) beating (1,3,5). In fact (2,3,4) is the unique optimum up to relabeling among all positive three-panel nine-ticket banks, at **every** positive deficit moment. Its deficit is stochastically smaller than every competitor's; only the two tied largest-hole banks require more than the first-row spectrum.

Measure lengths in units of 1/72. The (2,3,4) carry calculation gives two holes of size 5 and smaller holes of sizes 5/8^n, with multiplicities 2·3^n. All holes sum to 16. Thus its deficit tail at tolerance u is at most 16 in these units, and is exactly 2(5−u)_+ for u≥5/8. For any bank, first-row digit gaps g≥2 create true holes of size 7g−9, because the scaled copies have hull width 9 and their left endpoints are 7d.

* (1,3,5) loses by the carry theorem.
* (1,1,7) has a first-row hole of size 26; (1,4,4) has two of size 12; (3,3,3) has three of size 12. Their indicated holes alone give strictly larger tails for 0≤u<5/8, and no smaller tails for u≥5/8.
* (2,2,5) has four first-row holes of size 5. They contribute 4(5−u)_+, larger for 0≤u<5/8 and no smaller at higher tolerances.
* (1,2,6) has digits 0,1,2,3,6,7,8,9. Its first-row central gap is the hole (30,42), of length 12. The eight scaled copies of this hole, each of length 12/8, also survive. Indeed they sit at offsets (30/8,42/8) inside their respective length-nine child hulls. Other child hulls can intrude at most two units from either end, so none intersects these copies. These nine certified holes alone contribute 24−9u>16 when 0≤u<5/8. For u≥5/8 the central hole alone suffices: (12−u)_+≥2(5−u)_+.

This exhausts the seven partitions of nine into three positive parts. Every competitor has a strictly worse tail on a nonempty interval, proving strict comparison of every positive moment. This proof needs the full carry law only for the competitors whose largest holes already agree with the winner. It is a synthetic spend model, not an assertion about prime gaps.
