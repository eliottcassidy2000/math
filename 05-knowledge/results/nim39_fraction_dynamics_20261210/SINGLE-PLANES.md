# Every hidden Collatz XOR has a single four-coin witness

**PROVED with a finite transition certificate.** Fix h≥2 and ordinary accelerated Collatz, T(n)=n/2 for even n and (3n+1)/2 for odd n. Label each of the 2^h addresses by its h-bit parity itinerary Q_h(n), least significant bit first. As P ranges over four distinct addresses with old XOR zero, the values of the new XOR are **exactly all multiples of four below 2^h**. Thus every nonzero syndrome allowed by the whole-population information theorem already has minimum support four. A population with old count parity zero and old address XOR zero has no two-point support, since two distinct addresses have nonzero XOR. [Whole-population result](INFORMATION-LOSS.md) · [Welter losing-plane criterion and parity recurrence](FOUR-COINS.md)

The low two itinerary bits equal the low two address bits, proving necessity. For target zero take any plane containing the top-bit direction: toggling the top input bit toggles precisely the top output bit. For a nonzero target with first set bit at position l≥2, it suffices to construct for the shifted target whose first set bit is 2, then multiply all addresses by 2^(l−2). This uses Q_h(2x)=2Q_(h−1)(x). A normalized witness has one coin in each class modulo four.

## Prefix invariant

Start with the raw two-bit prefixes (0,1,2,3). Their XOR is zero and their three-bit coded XOR is 4. Suppose four prefixes r_i of length j≥2 have been fixed, with XOR zero. Record for each row its odd-step count m_i before time j and its tail t_i=T^j(r_i). The next input bits k_i may be any even-parity four bits; then the enlarged prefixes r'_i=r_i+2^j k_i still have XOR zero. Their first j steps retain the old parity words, and at time j the new tail argument is

    u_i = t_i + 3^m_i k_i.

Indeed each of the first j affine branches divides the input difference by two, multiplying it by 3 at an odd step. Since 3^m is odd and XOR_i k_i=0, the XOR of the time-j output bits remains XOR_i (t_i mod 2), already fixed by the prefix. The extended counts and tails are

    m'_i = m_i + (u_i mod 2),          t'_i = T(u_i).

It is the bit at time j+1 that the choice of k can steer. That bit of the new syndrome is XOR_i (t'_i mod 2), even if a later extension changes individual raw bits at that time.

## The five-set certificate

Use the eight row types s=4(m mod 2)+(t mod 4). There are 330 unordered multisets S of four such types. Before each choice, reveal one more tail bit g_i=floor(t_i/4) mod 2 per coin. For an even lift k, the successor type uses only these data: write s_i=4e_i+v_i, then calculate

    u_i = v_i + 4g_i + (1 if e_i=0 else 3) k_i,
    s'_i = 4(e_i xor (u_i mod 2)) + (T(u_i) mod 4).

This is exact since 3^m modulo eight is 1 for even m and 3 for odd m. Knowing u_i modulo eight determines T(u_i) modulo four. The new output bit is the parity of the four s'_i. Sorting the types is legitimate because coin permutations preserve each rule and both parity constraints.

For a set W of row multisets and b=0,1, define P_b(W) by the following finite predicate. S belongs precisely when **for every** four-bit revelation g **there exists** an even four-bit lift k such that the successor has parity b and belongs to W. The real future tail bits are known on each concrete prefix; quantifying over all g gives a certificate uniform in those bits. Write W₀ for all 330 multisets and generate sets by these two predecessors. The complete table is:

| Set | Size | P₀ of this set | P₁ of this set | Contains (0,0,5,6) |
| --- | ---: | --- | --- | --- |
| W₀ | 330 | W₁ | W₂ | yes |
| W₁ | 298 | W₃ | W₄ | yes |
| W₂ | 292 | W₃ | W₄ | yes |
| W₃ | 294 | W₃ | W₄ | yes |
| W₄ | 276 | W₃ | W₄ | yes |

**FINITE-EXACT.** Each entry compares sets elementwise, not by cardinality alone. The replay enumerates the 330 sorted states, 16 revelations and 8 even lifts per revelation using the two elementary updates above. Its breadth-first set construction stops exactly at these five sets. [Transition certificate and constructive replay](check_single_planes.py)

For the initial raw prefixes the odd counts are (0,1,1,2), the tails are (0,1,2,8), and the sorted type is (0,0,5,6). To realize any prescribed remaining word, start with W₀ for the empty suffix and take predecessors in reverse bit order. The initial state belongs to every resulting set in the table. The definition of predecessor now chooses raw bits forward, preserving distinctness through the four different low prefixes. This proves sufficiency at every finite h. In particular the table is independent of the requested precision.

**Multiplicity bound.** For a normalized target at depth h≥3 there are at least 8·2^ceil((h−3)/2) distinct witnessing planes with one coin in each residue class modulo four. Count the labeled even lifts that emit b and reach the recurrent set for the following bit c. The minimum over the recurrent set for b and every revelation is respectively 2, 1, 2, 2 for (b,c)=(0,0),(0,1),(1,0),(1,1), by the same exhaustive transition table. Append a dummy zero for lookahead at the last real bit. Of the h−3 transitions at most floor((h−3)/2) are 0→1, since they cannot be consecutive and the sequence ends in zero. Every other transition has at least two lifts. Finally any of the eight even choices of raw top bits preserves the completed syndrome. Distinct histories produce distinct planes because their four low residue classes label the coins uniquely.

**Infinite version.** For an infinite prescribed continuation, W₃ certifies a next 0 and W₄ a next 1. Both have the same two predecessors. Knowing the next two requested bits allows a lift that emits the first and lands in the set for the second. Iteration constructs four distinct 2-adic addresses with input XOR zero and the prescribed full output XOR. For the identically zero syndrome the permanent plane {2,3,18,19} gives a witness. The 2-adic addresses for an arbitrary infinite target need not be nonnegative integers. [Permanent Collatz planes](PARITY-ENERGY.md)

## Where a more restrictive construction fails

If the plane must consist of two adjacent even/odd pairs, put D_h={Q_h(2x) xor Q_h(2x+1)}. Nonzero accessible syndromes in this family are exactly the nonzero pairwise XORs from D_h. **FINITE-EXACT:** through h=6 these include every allowed nonzero value. At h=7 the only missing value is 76, so all larger adjacent-pair boards omit every mask congruent to 76 modulo 128. The unrestricted plane {5,7,8,10} already realizes 76. It has old XOR zero. This distinguishes the existence result from any claim of high probability: random four-coin planes have vanishing preservation density even though every allowed output syndrome has a witness. [Energy and density bound](PARITY-ENERGY.md)

Run from the repository root:

    python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_single_planes.py
    python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_single_planes.py 32 0x87654320

The first command regenerates the complete five-set certificate, constructs every permitted target through h=10, and checks the witnesses by direct integer Collatz iteration. The second constructs a chosen target.
