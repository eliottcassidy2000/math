# Every simplicial complex is a roster-restricted totient support projection

**Status: PROVED** for a chosen prime roster. Full inverse-totient fibres are not claimed to have the prescribed support complex. This upgrades the [graph ledger](riemann_carmichael_unpinned_graph_guards_20261210.md) from pairwise conflicts to genuine higher-order obstructions.

Let Delta be any finite downward-closed family of vertex sets containing the empty set, and F its collection of minimal forbidden sets. There is an odd part D and an allowed roster whose admissible supports, projected onto a distinguished set of optional primes, are exactly Delta. Moreover there is a closed cost polynomial with the auxiliary primes unpinned.

## One guard per minimal forbidden set

Choose a prime q_F for each F, so no q_F divides another q_G-1, by ascending choices congruent to 2 modulo earlier guards. Let W be all odd prime factors of the guard predecessors. For optional vertex i choose a prime p_i with the following prescriptions:
- p_i=1+q_F mod q_F^2 if i belongs to F, and p_i=2 mod q_F otherwise.
- p_i=1 mod every prime of W.
- Choose them increasingly above all the guards and W, taking p_i=2 modulo every earlier optional prime.

Guard primes may be restricted to be bigger than 3; then all these CRT residues are units and their moduli are disjoint as required. Both guard and optional costs v2(p-1) may be prescribed independently by the usual power-of-two congruence. The primes exist by [Dirichlet's theorem](https://arxiv.org/abs/0808.1408). Let Q consist of the guards and all odd predecessor primes of the optionals and guards. No optional belongs to Q. The allowed roster is Q together with the optionals.

Write B_q=sum_(r in Q) v_q(r-1). At guard row q_F set the odd target exponent to B_(q_F)+|F|-1. No other guard affects the debit there. If optional set I is selected, its guard-row residual is precisely |F|-1-|I intersect F|, independent of whether q_F itself is selected. Negative residual is impossible; positive residual forces q_F as the absorber; zero leaves it free.

At every nonguard q in Q use the whole-roster debit plus one as the target exponent. This intrinsically forces q into the support, and its positive residual causes no obstruction once q is selected. Outside Q the valuations of every allowed predecessor vanish, so no additional rows are needed. The only surviving optional tests are therefore I not containing F for all minimal forbidden sets, exactly membership in Delta.

With fixed nonguard cost c_0, optional costs c_i and guard costs h_F, the exact support-cost polynomial is
`z^c_0 sum_(I in Delta) z^(sum_(i in I)c_i)
  * product_(F: |I intersect F|<|F|-1) z^h_F
  * product_(F: |I intersect F|=|F|-1) (1+z^h_F).`
An individual support determines a unique odd representative via the valuation ledger. If all guards are retained, the polynomial becomes the appropriately shifted weighted face polynomial of Delta.

## A three-way conflict that every pair misses

Take the one forbidden triple on three vertices. Use guard 7, optional primes 43,127,211, and the remaining roster primes 3 and 5. Their odd predecessors are 21,63,105 for the optionals, and the guard's is 3. Set D=3^6 * 5^2 * 7^2=893025. The 3 and 5 rows force their absorbers. The 7 row has residual 2-|I|. Every pair of optionals is feasible but the triple is impossible, so a pairwise conflict graph cannot encode this roster without auxiliary data.

All optionals and the guard cost one, and the fixed cost is 3. With no optional there is one support at cost 4. Each singleton forces the guard (three supports at cost 5). Each pair can either omit or keep the guard (three more at cost 5 and three at cost 6). Hence the exact polynomial is z^4+6z^5+3z^6, also obtained by the sixty-four allowed-roster masks.

This realization does not control outsiders. Its conclusion is limited but exact: within a conditioned ledger, the conflict geometry can be any simplicial complex, not just an independence complex of a graph.
