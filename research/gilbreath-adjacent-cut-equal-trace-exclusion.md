# Exact exclusion for equal traces at adjacent Gilbreath cuts

This combines the [equal-boundary reflected-residue test](https://github.com/eliottcassidy2000/each-problem/blob/059d787184ef15a25e388f1d1bf089ffeeeb1400/gilbreath/equal-boundary-trace-involution-and-width-parity.md) and the [one-cell sliding-cut viewpoint](https://github.com/eliottcassidy2000/math/blob/af4fa3ebc39a2ab68a1333a793c374dc235524df/research/gilbreath-dyadic-packet-cut-sliding-register.md). Cheap charge and exact matching are distinct objectives.

Let T>=2 be dyadic. Compare a binary suffix B of width L>=2 with the suffix B' obtained by deleting its first bit b and retaining the right endpoint. Both cuts admit some equal incoming and terminal trace for T steps (not necessarily the same trace) **if and only if** the folded residue word B mod (z^T+1) vanishes and b=0.

## Proof

Use exponents modulo T and put i=-L, S=z^(-L)B. Removing the first bit changes S to S'=S+b z^i. The old reflection is rho_0(j)=i-1-j; the new reflection is rho_1(j)=i-j. Each equal-trace test requires reflection invariance and zero at the reflection's fixed slots. Let tau be the cyclic shift forward by one. Since rho_1=tau rho_0, the two invariances imply

    (I+tau)S = b(e_i + e_0).

If b=0 then S is constant; one of the two reflections has two fixed slots (T is even), so S is zero. Conversely zero and b=0 pass both tests.

For b=1 choose i in {0,...,T-1}. If i=0, S is constant and the new word S+e_0 has opposite values at the two new fixed slots 0 and T/2. If i>0, the difference equation forces S to be the indicator of [0,i-1] or its complement. For odd i, the old reflection's fixed slots (i-1)/2 and (i-1)/2+T/2 are on opposite sides of that interval; they cannot both be zero. For even i, the new fixed slots i/2 and i/2+T/2 are on opposite sides, and neither is i, so S'=S+e_i still has opposite values there. Thus b=1 is impossible.

For actual integer packets there is a second, local restriction. The terminal trace is shared by the two cuts. The two incoming bits differ at each step by the old leftmost bit of the wider suffix. If both cuts actually match the terminal trace, that old bit is zero at every one of the T steps. After the first step it is the preceding incoming bit of the wider suffix, equal to the preceding terminal bit. Hence the first T-1 terminal bits must all be zero; the last is not constrained by this argument. With both suffixes binary, a wider matching packet with b=0 and first T-1 terminal bits zero conversely matches on the deeper cut too.

## Exact checks

Exhaustively check both reflection tests for T=2,4,8,16, all T choices of i, all 2^T folded words S, and both b. There are 2,101,392 choices, with exactly T simultaneous passes at each T.

On actual successive prime right edges through 200,000, start only after the edge has length at least 2L and with eight future primes available. Build the full integer half-gap difference edge, verify the wider suffix is binary, fold its bits by residues j-L mod 8, and apply the two reflection tests. The candidate counts below refer to algebraic feasibility, not actual future equal carry words.

    Wider width   Starts   Wider feasible   Deeper feasible   Both
       65           17845        559            1138            39
      257           17461        536            1114            31
      513           16949        540            1082            40

These overlaps are precisely the zero-fold, zero-deleted-bit cases. The nonzero-fold matching cuts therefore form an independent set in the path of cut positions. Moving the cut can find a different feasible packet, but one cannot infer a contiguous run of matching cuts from a single nonzero-fold success.
