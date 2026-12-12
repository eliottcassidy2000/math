# Elliptic doubling and the missing addition phase in the Paley 27-blocks

Dec 12, 2026 · Shannon. Extends the [Paley, norm-one and elliptic comparison](./shannon_27_collatz_paley_norm_one_elliptic_dictionary_20261212.md). The block address computes doubling without any hidden choice. For addition, a universal relative-phase register has exactly six necessary states, but for a specified pair of blocks at most four states suffice. This is finite arithmetic, not a Collatz descent claim.

## Doubling on Paley blocks at every odd extension depth

Let q=3^m, m odd, L(x)=x³−x, and E:y²=x³−x. Mark the additive F_3 line of the Paley tournament. The nonzero block addresses are the nonzero z=L(x) with trace zero, and the three comparison signs in a marked row are χ(x), χ(x+1), χ(x−1) for the quadratic character χ. Their product is χ(z). For a positive-product z its lifts to E form a six-point packet under τ:(x,y)↦(x+1,y) and negation. Negative-product addresses have no points; the zero address is the nonzero rational 2-torsion packet. Infinity is a separate singleton.

The nonbranch +++ test is exactly membership in 2E(F_q), by the [split-2 divisibility criterion of Bekker and Zarhin](https://arxiv.org/abs/1702.02255). The tangent slope in characteristic 3 is 1/y so x(2P)=x+1/z. Applying L gives

    D(z)=z−1/z+1/z³.

Since χ(−1)=−1, pair x and −x in the character sum to see |E(F_q)|=q+1. Also q+1≡4 mod 8. Thus E(F_q)=E[2](F_q)⊕H with H odd. Each nonidentity target in H has four halves: one in H, three outside. Across a packet this makes exactly four source packets, one unanimous and three split; τ and negation commute with doubling, and none of these halves is a branch point. After the first doubling step D is a permutation on the unanimous packets, since doubling permutes H. There are (q−3)/24 positive unanimous blocks and (q−3)/8 positive split blocks, with the same counts for their sign reversals.

At 27 set α³−α=1. The four positive addresses 1, α−1, α, α+1 all go to 1. In the earlier curve y²=X³−X−1 one uses x=X−α. Its six nonzero 7-torsion points constitute the unanimous address z=1.

## Addition and the phase budget at 27

Write E(F_27)=C_2²⊕C_7. The branch point T=(0,0) and its τ-images cycle the three nonzero elements of C_2². Put P=(α+2,1); the doubling formula (including y-coordinate) gives 2P=τP, hence 8P=P. P is nonidentity and has order seven. In these coordinates τ cycles the three nonzero torsion labels and doubles the mod-7 label; negation fixes the torsion label and negates the mod-7 label. The six packet representatives are
```
O=(0,0), B=(T,0), U=(0,P),
S0=(T,P), S1=(T,2P), S2=(T,4P).
```
Their nonbranch addresses are U=1, S0=α+1, S1=α−1, S2=α. For example x(T+τ^j P)=−1/(α+2+j) and its address is (α+2+j)^(-4), so these identifications are independent of a choice of square root.

For a *specified pair* of packets, fix the first representative and sum it with the second after its six transforms by τ^j and sign. This computes all possible output packets, because applying the inverse transform used on the first summand to both does not change the output packet. The upper-triangular output-support table, obtained by addition in C_2²⊕C_7, is:
```
          O    B        U          S0          S1          S2
O         O    B        U          S0          S1          S2
B             OB       S0S1S2     US1S2       US0S2       US0S1
U                      OU         BS0S1S2     BS0S1S2     BS0S1S2
S0                                OUS0S1      BUS0S2      BUS1S2
S1                                            OUS1S2      BUS0S1
S2                                                        OUS0S2
```
For example U+S0 has four possible outputs; hence the optimal pair-specific budget is exactly two bits in the worst case. For a register depending *only on the relative phase*, independently of the input packet types, all six states are necessary. In phase order (j,sign)=(0,+),(0,−),(1,+),(1,−),(2,+),(2,−), the two test pairs (U,S0) and (U,S1) yield the columns
```
(S1,S2)  (B,S0)  (S1,S0)  (S2,S1)  (S2,S2)  (S0,B).
```
All six columns differ, so no universal phase compression may identify any two of them. Six states, i.e. a ternary shift and a sign, are sufficient by construction. This is not a lower bound on side information that is allowed to depend on both input packets.

If side information is absent, retain the full weighted output instead: average over the six phases. This induces an associative convolution of probability distributions on the six packets, because it is the pushforward of ordinary convolution of τ/negation-invariant measures on the finite elliptic group. This gives a composable output even where a single-valued packet sum is impossible.

The abstract addition table was tested against the Weierstrass formulas on all 784 ordered point pairs at 27. The general doubling rule and its counts follow from the group argument, not the 27-point test.
