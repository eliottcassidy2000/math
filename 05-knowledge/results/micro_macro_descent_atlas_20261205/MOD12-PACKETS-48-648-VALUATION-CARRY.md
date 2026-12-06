# Four mod-12 packets and a valuation carry between 48 and 648

Companion to [Octal carry and the prime-three gate](OCTAL-CARRY-PRIME-THREE-COLLATZ.md) and [the paired prime rows](../paired_prime_collatz_20261003.md). Exact statements below, no convergence claim. For broader context see [Applegate–Lagarias on inverse 3x+1 trees](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf).

Write \(T_\epsilon(n)=n/2\) when even and \((3n+\epsilon)/2\) otherwise, and \(S_\epsilon(n)=(3n+\epsilon)/2^{v_2(3n+\epsilon)}\) for positive odd \(n\). The following is the mod-12 board, with the four cells of each row indexed by residue mod 4.

| mod 3 | 0 mod 4 | 2 mod 4 | 1 mod 4 | 3 mod 4 |
| --- | --- | --- | --- | --- |
| 0 | 0 | 6 | 9 | 3 |
| +1 | 4 | 10 | 1 | 7 |
| -1 | 8 | 2 | 5 | 11 |

The two unit quadruples are 4 and 8; the two exact doubles on unit rows are 10 and 2. The zero row has two halving cells (one exact double and one multiple of 4) and two odd cells. The four unit odds can be read as two signed pairs \(6j\pm1\). The zero row is not deleted from the input board: 27 lives there. It is never a destination of an odd shortcut, since \(2T_\epsilon(n)\equiv\epsilon\bmod3\) for odd \(n\).

## Four copies versus four ternary digits

The first four mod-12 packets are \(n=r+12q\), \(q=0,1,2,3\), at fixed \(r\). Together they give \(r\bmod3\) and the full \(n\bmod16\), equivalently \(n\bmod48\). This is the smallest modulus that carries both the row and four exact shortcut parity decisions. Two inputs with difference \(2^j\) times an odd integer agree for \(j\) decisions, with their differences successively multiplied by 1 or 3 and divided by 2; they differ at the next decision. This also proves every binary word of length \(k\) has exactly one address modulo \(2^k\). The reverse central-table read \((x-\epsilon)/6\bmod8\), where \(\epsilon=\pm1\) is chosen by \(x\bmod3\), uses exactly these same factors: mod 3 chooses the rail and mod 16 supplies the bit spent by division by 2.

The alternative packet \(648=8\cdot81\) has only three dyadic digits but four ternary digits. In the old 27-centered bank,
\[
3(189+648q)+1=8(71+243q)
 =3(379+1296q)-1\ \big/2 ,
\]
where the rightmost expression means \((3(379+1296q)-1)/2\). Thus the paired starts land at the same \(Y=71+243q\) after three plus or four minus shortcut steps, respectively, and have the same accelerated odd landing. The first omitted binary digit actually matters: \(Y=71\) versus \(Y=314\) for \(q=0,1\). Because \(243\) is odd, prescribing any \(k\)-bit continuation of either shortcut from \(Y\) fixes exactly one \(q\bmod 2^k\). Independently prescribing \(q\bmod3^r\) fixes exactly one \(q\bmod 2^k3^r\). Each combined finite address has positive representatives. This is an exact two-way refilling rule, not freedom to vary \(q\) along a fixed orbit.

## Move the center: a carry that survives arbitrarily many actual odd jumps

The marked 189-packet cannot return to itself by any positive odd-jump word: every odd landing is a unit mod 3. To get a truly repeatable packet, choose the center from the branch, not from the height record. For \((3n+1)/8\) the rational fixed point is \(1/5\). The two header requirements \(5n\equiv1\bmod8\) and \(5n\equiv1\bmod81\) give \(n\equiv389\bmod648\).

Put \(D=5n-1\). On a legal exponent-3 odd jump,
\[
D'=\frac{3D}{8}.
\]
It spends three powers of 2 and earns one power of 3. Between the two registers, this is an exact exchange, without an additive correction. It executes an exact exponent-3 odd jump iff \(v_2(D)\ge4\), since \(5(3n+1)=3D+8\). It stays in the marked packet for \(L\) such jumps (including both endpoints) iff
\[
81\cdot 8^{L+1}\mid D .
\]
Necessity follows from the final dyadic header; sufficiency guarantees all jumps are integral with odd landings and every header remains valid. To give the least positive start, set \(H=81\cdot8^{L+1}\), take the unique \(u\in\{1,2,3,4\}\) with \(Hu\equiv-1\bmod5\), and set \(n=(Hu+1)/5\). Examples: 1037 -> 389 (one jump); 16589 -> 6221 -> 2333 (two); 265421 -> 99533 -> 37325 -> 13997 (three). The carry can be as long as desired, but the least start grows on the scale \(8^L\); no fixed positive integer carries forever.

Explicit switch cost: when an exact exponent \(a\) replaces 3, the update is
\[
D'=(3D+8-2^a)/2^a.
\]
If \(s=v_3(D)\ge1\), retaining the newly earned digit (so \(v_3(D')\ge s+1\)) is equivalent to \(a\equiv3\bmod 2\cdot3^s\), because \(2\) has order \(2\cdot3^s\) modulo \(3^{s+1}\). For \(a\ne3\) this forces a much larger exponent. Conversely if this congruence fails, the exact new valuation is \(v_3(8-2^a)\), not just an upper bound. Thus a block can bank ternary digits, but it cannot hand them off unchanged to a generic adjacent exponent.

The same affine change works for either sign and any constant exponent \(b\ge1\): put \(D_b=(2^b-3)n-\epsilon\). Then \(D_b'=3D_b/2^b\) when exponent \(b\) is legal. The exponent-switch penalty and residue-class availability, not the mere existence of an unbounded register, are where this could matter for a descent proof.

## One fixed landing: the exact ternary odometer

For a fixed positive odd unit landing \(y\), use its first exponent \(a_0\ge3\) with \(2^{a_0}y\equiv82\bmod243\). The old \(189\)-bank's inverse exponents are exactly \(a_0+162j\), \(j\ge0\); this follows from the order of 2 modulo 243 and initial mod-8 header. Put \(M=2^{162}\) and \(n_j=189+648q_j=(2^{a_0}M^j y-1)/3\). For distinct \(j,k\),
\[
v_3(q_j-q_k)=v_3(j-k).
\]
Indeed the numerator before dividing by \(243\) equals a 3-adic unit times \(M^{|j-k|}-1\), of valuation \(5+v_3(j-k)\). In particular the first \(3^r\) indices hit every ternary carry modulo \(3^r\) once. More precisely \(q_{j+3^r}\equiv q_j-3^r \pmod{3^{r+1}}\), since \((M-1)/243\equiv1\bmod3\) and \(2^{a_0}y/8\equiv2\bmod3\). The shift \(j\mapsto j+1\) therefore gives a single full cycle at every ternary depth. These are alternate predecessors of the **same** \(y\), not successive forward iterates. This controller is onto in ternary precision, but at fixed \(y\) its dyadic choices are restricted by the fixed landing condition.

## What this buys

48 is the tiled read-head, 648 is a choice of header, and \(5n-1\) is the actual quantity transported. There are two genuinely unbounded carries: the inverse exponent index reads every ternary refinement, while consecutive real exponent-3 jumps exchange dyadic depth for ternary depth at exactly 3-for-1. Neither allows a freely chosen move for a prescribed start. The next proof target is a forced entry or a useful digit-losing handoff, rather than a larger table. In particular any proposed transfer that retains all earned ternary digits across different exponents has the exact exponential congruence cost above.
