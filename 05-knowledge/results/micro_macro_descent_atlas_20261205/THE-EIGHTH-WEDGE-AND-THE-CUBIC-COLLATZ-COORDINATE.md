# The one-eighth wedge, its central cell, and the cubic Collatz coordinate

Companions: [the multiplication wedge and blue tilings](https://github.com/eliottcassidy2000/math/tree/ad80fa927e9e630fc39ce64b87a23198eaba239b/05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130), [the octal carry and prime-three gate](OCTAL-CARRY-PRIME-THREE-COLLATZ.md), [the mod-12 lifts](MOD12-PACKETS-48-648-VALUATION-CARRY.md), and [fourth-power address recovery](FOURTH-POWER-ADDRESSES-CUBIC-DIGITS-AND-PRIME-PACKETS.md).

## 1. Compression of the table versus compression of its arc

For odd \(m=2k+1\), retain cells \(1\le a\le b\le k\). Take centered representatives of nonzero residues; independent sign changes move both entries into \([1,k]\), and transpose sorts them. The omitted products are reconstructed by restoring their individual signs, with the zero row and column free. The fraction retained is
\[
\frac{k(k+1)}{2m^2}=\frac18-\frac{1}{8m^2}.
\]
These are independent orbits if one assumes only signed row/column reflection and transposition; knowing the modulus and multiplication law imposes further structure and of course allows direct evaluation of all cells. The wedge indexes exactly the free chords of the fixed-path tiling on \(k+2\) vertices via \((a,b)\mapsto(a-1,b+1)\); the product values are not themselves binary blue-line data.

For a Collatz readout one cell suffices: \(c=k^2\bmod m=4^{-1}\bmod m\). For \(m\ge3\) write uniquely \(m=4n+\epsilon\) with \(n>0,\epsilon=\pm1\). The complementary entries \(c,m-c\), in increasing order, are \(n,x=3n+\epsilon\). Indeed for \(m=4n-1\) the inverse of 4 is \(n\), and for \(m=4n+1\) it is \(-n\bmod m\). The marked modulus is part of the data. The unmarked product \(c=4\), for example, occurs at \(m=5\) and 15, with source 1 and 4 respectively. More generally the two possibilities \(m=4c-1\) and \(m=(4c-1)/3\) occur exactly when \(c>1\) and \(c\equiv1\bmod3\), and then their source parities are opposite.

## 2. One table-coordinate update covers both signed maps

Use the shortcut \(T_\epsilon(n)=n/2\) on evens and \((3n+\epsilon)/2\) on odds. The sign and bit \(b=n\bmod2\) are read as \(\epsilon=(-1/m)\) and \(b=(1-(2/m))/2\) by the supplementary quadratic characters. Thus mod 8, at \(1,7\) the branch is even (sign +,− respectively); at \(3,5\) it is odd (sign −,+ respectively).

On an even branch \(x\) is odd and the actual arc is
\[
n\longmapsto \frac{x-\epsilon}{6}.
\]
The table label mod 8 tells us to take this branch and its sign. If only \(x\) is supplied **and it is known to be an upper entry from an even branch**, then \(x\bmod3\) selects \(\epsilon\); \(x\bmod8\) alone cannot choose it. The octal landing \(d=(x-\epsilon)/6\bmod8\) needs \(x\bmod48\), a sharp joint modulus: adding 48 preserves sign/oddness and shifts \(d\) by 8, and the two sign rows together have no smaller period recovering both. At fixed sign, look only at \(x\equiv\epsilon\bmod6\).

Put \(J(m)=(m+\epsilon)/2=2n+\epsilon\). Then the *next table label on the same sign rail* is exactly
\[
M_\epsilon(m)=4T_\epsilon(n)+\epsilon=3^bJ(m).
\]
Thus the table treats both rules as “halve the normalized odd label,” with multiplication by 3 precisely on the odd branches. In that branch \(J(m)\) by itself would land on the opposite sign rail; multiplication by 3 restores the sign. The signed normalization \(s=\epsilon m=1+4(\epsilon n)\) then gives the same formula \(3^b(s+1)/2\) on both positive and negative integer starts. This is a change of address for the shortcut, not a simplification that removes its convergence problem.

## 3. The cubic factors are the two table labels and the height

Let \(U(t)=(t^3-t)/6\), and now use a different name \(R_\epsilon(n)=U(4n+\epsilon)/4\) for the register. Factor:
\[
U(m)=\frac{4n m J(m)}3,\qquad
M_\epsilon(m)=\frac{3^{1+b}U(m)}{n m\,4}.
\]
The unmultiplied factor \(J(m)\) is the next label on even steps and a third of the next label on odd steps. For actual positive sources this gives
\[
v_2(U(m))=2+v_2(n).
\]
For an odd source the upper entry is \(x=3n+\epsilon\) even, and since \(v_2(x^2-1)=0\),
\[
v_2(3n+\epsilon)=1+v_2(U(x)).
\]
So the **cubic readout of the table label** measures how many initial halvings an even start has; the **cubic readout of the upper entry** measures every factor of two in the odd jump, before the odd-to-odd acceleration. On the even chart \(x=6d+\epsilon\), the original divided-by-six move can also be written \(U(x)=d\,x(x+\epsilon)\); the two consecutive integer factors \(d\) and \((x+\epsilon)/2=3d+\epsilon\) have opposite parity, and \(v_2 U(x)=1+v_2(d)+v_2(3d+\epsilon)\).

The normalization \(R_\epsilon\) is not merely a valuation probe; it is an **invertible dyadic coordinate**. For \(m=4n+\epsilon,\tilde m=4\tilde n+\epsilon\),
\[
R_\epsilon(n)-R_\epsilon(\tilde n)
=(n-\tilde n)\frac{m^2+m\tilde m+\tilde m^2-1}{6}.
\]
The numerator in the last factor is 2 mod 4, so the rational factor is a 2-adic unit. Therefore \(R_\epsilon\) is an isometry and induces a bijection modulo every \(2^r\) (compatible with truncation). This also follows by checking \(R_\epsilon(n)=n(4n+\epsilon)(2n+\epsilon)/3\) modulo 2 and lifting one bit at a time; it is actually \(n\bmod4\) at the first two bits. The branch is \(R_\epsilon(n)\bmod2\). The \(r\) low bits recover exactly \(r\) future shortcut decisions, not an arbitrary continuation, via the classical [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). Keeping the modulus \(m\) in the name of an exact table is enough to recalculate forever; a fixed finite dyadic observation of \(R_\epsilon\) or a finite family of modular table tests is not. One shortcut loses one bit of precision in either address, and a full \(a\)-halving odd jump needs correspondingly deeper input precision.

There is a second exact one-eighth reading here, quite separate from counting cells. On even \(n\),
\[
\frac{R_\epsilon(n/2)}{R_\epsilon(n)}
=\frac{n+\epsilon}{2(4n+\epsilon)}
=\frac18+\frac{3\epsilon}{8m}.
\]
This is the cubic register's actual decay (approaching one eighth as height grows), not a spectral property of the wedge. Example: at \(m=25\) we read center 19 and complementary source 6, so \(6\to3\) and \(25\to13\) on the plus rail. The cubic values \(R_+(6)=650,\ R_+(3)=91\) give exactly \(7/50=1/8+3/(8\cdot25)\). Ordinary table multiplication does not become composition of these trajectories; it keeps the labels and supplies products.

Replay: checked the stated table-update, valuation and first-bit identities at sources 1..999 for both signs and exhaustively checked \(R_\epsilon\)'s residue permutations through 10 bits. All formulas above have direct proofs.
