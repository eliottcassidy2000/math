# Unequal cyclic supported swap with one active inner packet

In the [final-support minrank model](https://github.com/eliottcassidy2000/math/blob/31906f77eaf67636bbe51d3fbda389e1d42f35eb/research/cauchy-tate-swap-support-minrank-cyclic-packets.md), assign dimensions a,b,c>0 to the three named packets of a directed cycle 0→1→2→0. Each packet can have its own internal allowed moves (loops included). Assume the two smaller roles 1,2 have complete internal support, so that only packet 0 has internal missing pairs; its internal supported-swap error rank is r. Then the exact rank over the same field is

    max(ab+r, ac+r, bc).

The roles need not be ordered by size. This extends the [equal-shore identity](https://github.com/eliottcassidy2000/math/blob/b139b4e8e94c69e4f8d243c85ad63eb6502fd6f8/research/shannon-tate-swap-cyclic-three-block-exact-recursion.md) into an unequal-shore case.

## Proof

Use the missing-pair fitting matrix. Cross missing packets C_0,C_1,C_2 have identity diagonals of sizes ac,ab,bc, respectively. Let I_0 be the internal missing-pair packet, whose diagonal block needs rank at least r. Rows C_0 against columns I_0 are forced zero; rows I_0 against columns C_1 are forced zero. The two corresponding block-triangular minors, together with the C_2 identity, give the lower bound independently.

For the upper bound let D=max(ab,ac) and R=max(D+r,bc). Embed C_0 and C_1 as initial coordinate intervals in the first D positions of a shared R-dimensional space and read them by their corresponding coordinate projections. Embed C_2 as the first bc positions. Cross-to-cross off-diagonal blocks are all allowed, so this satisfies the three cross identities. Use a minimum-rank fitting factorization inside coordinates D+1 through D+r for I_0. It is orthogonal to C_0 and C_1 wherever required in either direction. Both I_0–C_2 blocks are unconstrained: their first-to-second-index moves are 0→1 and 2→0. Hence overlap between C_2 and the inner register is legal. This attains the lower bound.

## Consequence for actual tournaments

In scalar tournaments, complete internal support means the corresponding roles are singleton vertices. Thus the same public source–sink reversal used in the [Hamilton-path collar](https://github.com/eliottcassidy2000/math/blob/4b8315bb7e39c9b2e6e26e5c5207fb22ae6d457c/research/hadamard-chan-pak-strong-tournament-modular-collar.md) obeys a second exact law:
    
    R(C(T)) = R(T)+|T|.

Starting at one vertex and repeating the collar j times produces orders 1,3,5,7,9,… and ranks 0,1,4,9,16,… . The relative rank error tends to 1/4. In contrast, the locally transitive cyclic tournaments at the same odd orders have relative limit 1/8, and equal ternary substitution has limit 1/7. This separates three concrete constructions in one final-support model. The plateau max in the unequal formula is real: a large enough C_2 cross register can absorb the *entire* internal r budget. No conclusion about general linear transport with changing decompositions, nor Chan–Pak scalar realization, is asserted.
