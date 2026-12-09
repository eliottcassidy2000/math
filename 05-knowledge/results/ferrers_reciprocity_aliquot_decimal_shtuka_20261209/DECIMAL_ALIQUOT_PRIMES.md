# One actual prime carries a tournament extension, an aliquot phase, and two decimal basins

This uses [the 998001 paired-basin selector](../decimal_998001_synchronized_basin_cones_20261209/README.md) and the [20p aliquot clock](../aliquot20_base9_tournament_phase_decoder_20261209/README.md). The previously used prime class 1 mod 8 is adapted here so that all primes in the reciprocity tournament can instead be 3 mod 4.

## Joint selection theorem

After any finite list of distinct primes \(p_i>5\), all 3 mod 8, choose any prescribed signs \((p/p_i)\) to the next prime. Also choose a dyadic phase \(\alpha\bmod2^d\) and a pair of the digit-cube basins of the two decimal periods \(1/998001,\ 1/997002999\). These data can all be realized by one new prime \(p>5\), 3 mod 8, in the following precise sense:
- the Legendre signs give all desired arcs to the earlier vertices;
- the aliquot reading \(W=(s(20p)-108)/16\) has the prescribed phase;
- a fixed finite decimal suffix of W is a common repetition count q for the two decimal period words. One of the three physical prefix guards in the earlier selector makes their two cube basins precisely the chosen ones.

**Proof.** Write \(p=3+8r\). The divisor sum identity \(s(20p)=22p+42\) holds for \(p\nmid20\), giving \(W=11r\). First choose q by the prior selector with \(q\equiv\alpha\bmod2^d,\ q\equiv0\bmod5,\ q\equiv1\bmod11\). The combined modulus is coprime to 3, so the selector's mod-3 compatibility condition is vacuous. Choose \(L\ge d\) with \(10^L>q\). Demand \(11r\equiv q\bmod10^L\), which is a progression for p modulo \(8\cdot10^L\); it makes p equal to 3 mod 8 and 3 mod 5. For each earlier \(p_i\), demand a nonzero residue of the selected quadratic character. All these moduli are compatible, and the resulting progression is reduced. Dirichlet supplies infinitely many primes in it. The reciprocity sign makes the reversed comparison opposite, since both primes are 3 mod 4. The physical common repetition count is the suffix q, **not** a claim that the full W or p has the specified cube behavior.

Starting with an empty list and repeating this construction realizes every labelled tournament, thus each of the 64 fixed-path tilings on five labels. At each extension the earlier prime marks stay fixed. The dyadic phase can independently be set to the tiling's binary address (or any other desired phase), and the decimal basins are still freely selectable. The 10-node merge acts on the tournament only, not on the unmarked decimal register.

## A self-similar clock that preserves all pair signs

Multiplying the prime *address* by 9 preserves its Legendre signs at every earlier prime, since 9 is a square and the earlier primes are >5. In the new aliquot normalized coordinate the address action is \(F(W)=9W+33\). For all integer k≥1,
\[
 v_2(F^k(W)-W)=v_2(9^k-1)+v_2(8W+33)-3=v_2(k).
\]
Thus it is one \(2^d\)-cycle at every dyadic depth. For \(d=6\), moving through all 64 phases need not change the chosen tournament: choose a fresh prime at each shifted residue with the same Legendre directions. This is exact square invariance rather than a numerical resemblance to reciprocity. The action 9 on an address does not itself send a prime to a prime; the actual new primes are chosen by the progression theorem.

## A noncompactness test with a known answer

Fix the q chosen above and let L grow, demanding the zero-padded suffix q of width L at every refinement. Every finite depth admits genuine primes with the same earlier Legendre marks, phase, and decimal basin selections. But no single prime works at all depths: that would force \(W=q\), impossible because \(W\in11\mathbb Z\) and \(q\equiv1\bmod11\). In fact \(W=q+c\,10^L\) with \(c\ge1\) once \(10^L>q\), so every prime witness has
\[
 p\ \ge\ 3+\frac{8}{11}(q+10^L).
\]
The compatible local target \(W=q\) lives in the 2- and 5-adic completion of the register with 11 inverted; the obstruction is to retaining a single **integral** input and its height. This is an explicit instance of a finite-level algebraic synthesis that does not pass to one global arithmetic witness.


## A literal finite witness

The first four primes \(11,59,163,307\) and the final prime \(p=1710793375272763\) realize fixed-path tiling mask 45, using lexicographic free arcs of weights 1,2,4,8,16,32 and orienting \(i\to j\) when \((p_i/p_j)=-1\). The normalized aliquot reading is \(W=2352340891000045\), with phase 45 mod 64 and six-digit suffix 000045. Use repetition count 45 on both decimal periods. Without a guard, the first cube orbit is that of \(605530\cdot45\) and lands at 153. Use the three-block guard of value 1 on the second: the orbit of \(606285001\cdot45+1\) lands at 370. The [replay](replay.js) uses the factorization of \(p-1\) and the witness 2 to certify p, checks every comparison, and independently computes the two digit-cube orbits. No approximate distribution claim is used.
