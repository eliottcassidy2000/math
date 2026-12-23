# A four-letter successor with a prescribed lower residue

**PROVED with finite matrix identities.** Given any area-zero word
\(w\) in the [eight-vertex trade](chan-pak-eight-vertex-area.md),
any modulus \(m\ge1\) and any odd integer \(z\), one can append a
suffix so that the two actual counts are
\[
             H,\ H+2,\qquad H\equiv z\pmod m .
\]
The same four contact changes work throughout. The suffix length
can be fixed in advance as a function of \(m\) alone. Section 4
gives a direct construction of length \(O(m^2)\). Section 5
reduces this to \(O(m\log(2m))\). The appended letters add no area.
Nonzero letters are isolated in the shorter construction. Consecutive 2s in the direct version
also have determinant zero. We count the final two required guard zeros
as part of the suffix.

Thus at any fixed modulus all four input choices per ternary site
survive with a bounded length increase and one cut index. The
original first row and all positions can be kept. The applied
suffix may depend on its prefix. The boards are strong and have
height \(\Theta_m(3^{|w|})\) by the trade. No assertion of distinct
heights is implicit in recovering the word.

**More generally**, the same suffix procedure works on every
unaltered word with the exact pair
\[
               H,\quad H+2(1-\mathcal A(w)),\qquad H\equiv z\pmod m .
\]
Indeed all calculations of the lower count below work on every
reachable row, and the suffix begins with zeros, ends with the
guards and has area zero. Thus the gap is preserved exactly. We
write \(A=\mathcal A(w)\) below when discussing the input.

## Zero extra sites for a marked repair

**PROVED.** Keep the entire first row and the chain order. No
balancing sites are needed. This applies the prefix complement from
the [alternating endpoint argument](chan-pak-alternating-endpoints.md)
to the skew coefficients of the area. The unmodified
eight-vertex block uses the return arc \(6\to0\) in its masks.

For word letters \(2u_i+v_i\) put \(u_0=u_{n+1}=0\). Then
\[
 A=\sum_i(u_i v_{i+1}-v_i u_{i+1})
   =\sum_{i=1}^n c_i v_i,\qquad c_i=u_{i-1}-u_{i+1}.
\]
The edge sum runs from 1 to \(n-1\). The empty word is already
balanced. Otherwise \(S=\sum c_i=u_1-u_n\) has magnitude at most one.
Complement successively the first \(j\) bits of the second row, for
\(0\le j\le n\). The area moves from \(A\) to \(S-A\) in steps of
magnitude at most one. The endpoints cannot both be strictly positive
or both strictly negative because they are integers summing to \(S\).
Take the first zero, retaining only \(j\) for inversion. Both boards
use this same recoding. Only their four fixed contacts differ.

**Exact distribution.** Write \(p=\sum |c_i|\), and let \(q\) count
negative coefficients. Complementing the bits with negative
coefficients expresses \(A\) as a Hamming weight on \(p\) bits minus
\(q\). Thus for fixed \(u\) exactly
\[
        2^{n-p}\binom{p}{q+s}
\]
second rows give area \(s\), with out-of-range coefficients zero.
The number of second-row flips needed to get zero is precisely
\(|A|\), since one can move the weight one step at a time. This
last minimization permits arbitrary sites. For the single prefix
operation we only claim existence.

The least possible number of successful rows at width \(n\) is
\[
 B(n)=2^{n-p_*}\binom{p_*}{\lfloor p_*/2\rfloor},
 \qquad p_*=n-[n\equiv1\pmod4].
\]
Indeed \(|p-2q|\le1\), and the central binomial probability is
nonincreasing with \(p\). The condition \(p=n\) requires alternating
bits along each of the two parity subsequences of
\(u_0,\ldots,u_{n+1}\). If the two fixed zeros are in different
subsequences this always works. In the same subsequence it works
exactly for an even number of steps. With an odd number, one repeat
suffices and is necessary. This proves sharpness, including \(n=1\).

**Unmarked optimal order of overhead, still keeping the original
first row.** Choose the least \(k\ge0\) with
\(2^k B(n+k)\ge2^n\). Use the low \(k\) bits of the original second
row, viewed as an integer, as \(k\) new first-row bits at the end.
Use the remaining integer as a zero-based rank among balanced
second rows for that extended first row. Each rank exists by the
inequality. The displayed weight formula counts the completions for
each next bit and so permits ranking and inversion. Stirling's estimate
gives \(k=\tfrac12\log_4 n+O(1)\). For the lower bound, fix an
original first row attaining \(p_*\). Appending sites cannot change the
first \(n-1\) coefficients, so each extension has \(p\ge n-2\).
The number of balanced outputs available is at most
\(O(2^{n+2k}/\sqrt n)\). Hence this leading cost is necessary in the
worst case when encoding into balanced words before the residue suffix.

The prefix repair can change the second row. For example, the
word 23 has area one, and complementing its first bit in the second
row gives 33 of area zero. There is no implication of success on
every unchanged word. This distinction matters for the
[eight-vertex census](chan-pak-terminal-eight-census.md).

## 1. Three long-zero transitions

Use the row convention and slot transitions \(M_d\) of the trade,
with the same output column \(F\) and indices 0 through 23. Start
from the lower row after the initial zero. Given modulus
\(m=abr\), where \(a,b\) are its full 2-part and 3-part and
\(\gcd(r,6)=1\), put \(L=12\varphi(m)\). Set \(Z=M_0\). One has
\[
 Z^2(Z-I)(Z-2I)(Z-3I)=0,\qquad
 R_i=\frac{Z^2}{i^2}\prod_{j\in\{1,2,3\}\setminus\{i\}}
                                      \frac{Z-jI}{i-j}.
\]
For a set of modes \(J\) use \(B_J(k)=\sum_{i\in J}i^kR_i\),
\(E=B_J(0)\). In particular \(Z^k=B_{\{1,2,3\}}(k)\) for \(k\ge2\).
Use mode sets \(J=\{1,2,3\},\{1,2\},\{1,3\}\) respectively
modulo \(r,b,a\), ignoring factors equal to one.

A block of length \(2L\) filled with zeros acts as \(E\).
A single nonzero letter \(d\) after \(L+j\) zeros in this block acts
as \(E+T_d(j)\), where
\[
               T_d(j)=B_J(j)(M_d-Z)B_J(-j-1).
\]
Indeed high powers of the excluded mode vanish, and powers of all
unit modes have period dividing \(L\). For the dyadic part, the two
unit projectors separately can cost one bit of precision. Work
modulo \(2a\) before division by two. The factor 12 guarantees the
extra precision and \(B_{\{1,3\}}(k)\) is 2-integral for every
integer \(k\), since the two odd powers agree modulo two and the
sum of their projectors is 2-integral. Take \(j=0,1,2\) for the
direct construction. For a longer phase list one can multiply \(L\)
by a bounded constant so that all intervening zero runs are long
enough, in particular longer than \(4+\log_2 m\).
In a product of such blocks \(E\) acts as identity on their images.

For each fixed letter, any product of three \(T_1\)'s or of three
\(T_2\)'s vanishes, and a product of five \(T_3\)'s vanishes.
To see this for arbitrary phases, the matrix difference at a marked
site forces a test at one of the changed apex incidences. In any
slot assignment each apex has at most one initial and one final test.
An overridden last-site bit has no effect on the resulting row, so
this bound also holds for unfinished slots and arbitrary basis input
states. Equivalently, each \(B_J(k)\) is a rational linear combination
of \(Z^2,Z^3,Z^4\) by interpolation. Expand and use the same contact
degree bound between ordinary zero words. A separate finite check certifies this for every phase and every
mode set. Put \(A=M_d-Z\). For the required number of copies of
\(A\), check
\[
 Z^2 A Z^{i_1}A\cdots Z^{i_s}A Z^2=0,
 \qquad i_j\in\{2,3,4\}.
\]
There are nine products for each of 1 and 2 and 81 for 3.
Multiplication at the outer ends supplies any larger powers there.
Interpolation now proves the assertion for all phases.

## 2. The readings and their controls

Let \(y\) be the current row. The ordinary vertices have \(h=105\)
paths throughout, because the added chain is an ordinal extension.
Use \(P=y_2+y_4+y_8+y_{10}=y_{13}+y_{19}\), \(R=y_8+y_{10}\).
Here \(P\) counts two-path splits with the second slot starting at
a win of the first apex, and \(R\) also requires the first slot to
end at a win of that apex. Initially \(P=2214,\ R=494\). A new
site with first win bit \(u\) sends
\[
       P\mapsto 2P+uh,\qquad R\mapsto R+u(P+e),
\]
where \(e\) counts full paths ending at such a win and is zero after
a zero site, otherwise \(h\) times the preceding first bit. These
follow by assigning the site to either slot. In particular \(P\)
is always a unit at 5 and 7, and \(P=0,\ R=2\bmod3\).

For \(j\ge1\) let \(C_j\) be the change in the lower count on using
the two blocks of letter 1 in phases \(0,j\) instead of \(j,0\).
In a list consisting of letter-1 blocks, the effect of any set of
these swaps is additive. Terms of length three vanish, so the
difference uses the row **before the whole list** and equals
\[
 C_j=y(T_1(0)T_1(j)-T_1(j)T_1(0))F
       =2A_jP+B_j(h-R).
\]
For the full mode set,
\[
 B_j=-(2^j-2^{-j})/2,\qquad
 A_j=-B_j-\big((3/2)^j-(2/3)^j\big)/6.
\]
For the 3-part use \(A_j=-B_j\), with the same \(B_j\).
For the 2-part all \(T_1,T_2\) vanish. In the full set the first
two coefficient rows \((A_j,B_j)\) are
\((11/18,-3/4),(85/54,-15/8)\), of determinant \(5/144\).

**FINITE-EXACT matrix certificate.** The [checker](../04-computation/experiments/chan_pak_area_residue_pulses.py)
computes the commutator column. It has \(A_j\) on indices
\(2,4,8,10,13,19\), with \(-B_j\) additionally at \(8,10\)
and \(B_j\) at \(12,18\), whose row entries sum to \(h\).
Testing seven consecutive values suffices since the entries and
the displayed formulas are linear combinations of at most seven
distinct exponential sequences, the ratios of the three eigenvalues.

## 3. The exceptional primes

Modulo \(b\), let \(V=T_2(0)\). For every reachable lower row \(y\),
\[
                yVF=2\bmod3,\qquad yV^2F=0\bmod3 .
\]
The checker closes the span of the initial row under the four
transitions modulo three, obtaining dimension seven. For each column
\(v=VF,V^2F\) it checks the initial value and that \(y(M_d-I)v=0\)
on this basis for every letter. Thus using \(j\) copies of this block
in place of empty blocks gives an increment
\(j yVF+\binom j2 yV^2F\). The difference at two arguments is their
difference times a 3-adic unit. Hence it permutes the residues modulo
every power of three.

Modulo \(a\), let \(W=T_3(0)\). Direct multiplication gives
\(WZ=ZW=W,\ W^2=0\), so \(T_3(j)=W\) at every phase.
Write \(v=WF\). Then
\[
 yv=-2h+y_7+y_{19},\quad Zv=v,\quad
 y(M_1-Z)v=y_6+y_{13}+y_{19},\quad
 y(M_2-Z)v=y_1+y_7+y_{18}.
\]
The last two right sides are respectively \(e+P\) and its
second-apex counterpart. Precede a letter 1 by two zeros, then
append one zero and either 0 or 2. The letter 1 has no effect on
\(yv\bmod4\) because both \(e=0\) and \(4\mid P\) before it.
The optional 2 changes \(yv\) by \(2h\bmod4\) since the second
apex's split count after 10 is \(2h\bmod4\). The value \(yv\) is
even. Indeed \(yv\) is a difference modulo four of two odd path
counts with sufficiently many zero sites around the pulse, taking
the period for modulus four. Thus we can arrange \(yv=2\bmod4\).
Every subsequent isolated letter 1 or 2 with at least two preceding
zeros preserves this setting. With this choice \(j\) letter-3 blocks
vary the result by \(j yv\), covering the even increments modulo \(a\).

## 4. Direct construction

Let \(r_0\) be the part of \(r\) coprime to 35. After \(w\) append
two zeros, a fixed-length binary field written with letters 0 and 2
of length \(\operatorname{bitlength}(r_0)\), then
\[
                     00\,u\,00\,10\,v'\,00,\qquad u,v'\in\{0,2\}.
\]
The field allows \(P\) to take any residue modulo \(r_0\), by
\(P'=2P+uh\) with the win bit in place of \(u\). For each prime
dividing \(r_0\), avoid the at most four values making the final
\(P\) zero under any of the four settings. These primes are at
least eleven, so the Chinese remainder theorem permits this. The
later switch \(v'\) sets the dyadic slope as above, independently of
\(u\). The earlier switch \(u\) now ensures \(C_1\ne0\bmod5\).
Indeed it changes \(R\) by a unit modulo five and leaves \(P\bmod5\)
unchanged at every subsequent step, as \(5\mid h\). The coefficient
\(B_1\) is a unit there. The determinant from section 2 and the unit
condition on \(P\) imply \(\gcd(C_1,C_2,r)=1\).

Append the following fixed numbers of blocks, with zeros in unused
positions. In computing the baseline use all later blocks empty.

1. Use \(r\) pairs of each of the two phase types of section 2.
   Swap any number from zero through \(r-1\) of each type to obtain
   the target modulo \(r\), by the last gcd and additivity.
2. Of \(rb\) blocks use a multiple of \(r\) of the letter-2 type
   at phase zero. This preserves the first congruence since
   \(T_2^3=0\) and \(r\) is odd. Section 3 gives the target modulo
   \(b\). The preceding swaps did not affect the dyadic slope.
3. Of \(3m\) blocks use a multiple of \(3rb\) of the letter-3 type.
   This preserves the odd parts, since the binomial coefficients
   of orders 1 through 4 at a multiple of \(3rb\) are multiples
   of \(rb\), and \(T_3^5=0\). The multiplier is odd, so the
   even increments modulo \(a\) are all available.

The last two zeros are the terminal guards. The total appended length
is \(12+\operatorname{bitlength}(r_0)+2L(4r+rb+3m)\). This version
is implemented directly.

## 5. Compression by two polynomials

Write \(D=h-R-2P\), a unit modulo three. With \(S\) now denoting
the forward shift in \(j\), take
\[
 f(S)=(2S-1)(2S-3)(3S-2),\qquad
 g(S)=(S-2)(2S-1)(3S-2).
\]
The formulas of section 2 give
\[
 f(S)C_j=-6D\,2^j,\qquad
 g(S)C_j=\frac{5P}{6}(3/2)^j                       \tag{4}
\]
on the full modes. On the 3-part the first formula stays unchanged
and the second becomes zero. On the 2-part both are zero. Thus
\(O(\log(2m))\) phases suffice. We detail the order of operations
because the first part of the word sets the coefficients themselves.

**Set the dyadic target first.** After \(w\) use the dyadic slope
setting in section 3. Allocate a zero interval of length \(O(m\log(2m))\), with room for \(a\) optional
letters 3, separated from each other and from both ends by at least
\(4+\lceil\log_2(2m)\rceil\) zeros. Only for the dyadic calculation,
all these zero runs therefore act by the two unit modes at their
actual exponents. Expanding the product, each insertion contributes
the same \(W\) since \(ZW=WZ=W\), and all higher terms vanish.
This controls the dyadic output after all subsequent steps, which
use only isolated 1 and 2 blocks and zeros. For a total additional
length not divisible by \(L\), the baseline uses the known final
power of \(Z\) and the same \(W\) contributions. All lengths below
are fixed before choosing any letters.

**Prepare the odd parts.** Use a field of
\(\operatorname{bitlength}(r_0)\) digits, each made of \(2L\) zeros
and a single 0 or 2, in that order. Follow it by five phase-zero
blocks for optional letter 2, then all the swap pairs to be specified
below. The field digits give the ordinary binary recurrence for
\(P\bmod r_0\) since \(2^{2L}=1\bmod r_0\).
The five optional blocks add \(h2^{-1}\) each to \(P\bmod r_0\)
when active. Thus only six values per prime need be avoided to
keep \(P\) a unit at every prime dividing \(r_0\).

Reserve the swap pairs in groups of nine identical default pairs.
Modulo three the default product of each group is the projector,
since the difference from the projector of one pair has cube zero.
Each swap is zero on the output modulo three by section 2.
Consequently choose the number of active phase-zero blocks from
\(0,1,2\) to set the residue modulo three when \(3\mid m\). The
alternative count three higher preserves it. This alternative changes
\(R\bmod5\) by three equal units, since \(5\mid h\), the phases
coincide, and \(P\) remains a unit modulo five. It leaves the final
\(P\bmod5\) fixed. Choose between the two to ensure \(5\nmid D\).

**Apply the swaps.** Split \(r=r_1r_2\) into coprime factors, putting
in \(r_2\) precisely the full prime powers at primes dividing \(D\).
Thus \(5\nmid r_2\). Take a sufficiently large fixed multiple of
\(\lceil\log_2(2m)\rceil\) consecutive indices \(j=1,\ldots,k\).
Realize each signed combination in (4) by reserving individual pairs
in the correct default orientations and reversing them when needed.
For each sign of each coefficient reserve enough identical pairs,
rounded up to a multiple of nine. This permits the following choices
without changing length or the initial default list.

* On \(r_1 b\), binary sums of the first column of (4) achieve
  every required correction. At \(b>1\) the error is already zero
  modulo three, so divide the congruence there by three.
  The remaining coefficient is a unit, and binary digits can encode
  the simultaneous solution modulo \(r_1\max(1,b/3)\).
* On \(r_2\) correct the remaining error using the second column.
  Require its scalar digit sum to vanish modulo \(r_1\) as well,
  so its contribution there is zero. The coefficient \(5P/6\) is
  a unit at all primes of \(r_2\). After clearing a common unit, the
  digit sums use weights \(3^i2^{k-1-i}\) for \(0\le i<k\).
  With digits \(-2,-1,0,1,2\) they include every integer of absolute
  value at most \(3^{k-1}\). For \(k=1,2\) check directly. For larger
  \(k\) choose a digit of the target's sign or zero at \(2^{k-1}\)
  to match it modulo three. Subtract and divide by three. The
  required bound persists since \(2^k\le3^{k-1}\).
  This proves the digit assertion and gives both congruences by CRT.

All changes are additive even across the different phase types.
There are a bounded number of blocks per index and each block costs
\(2L=O(m)\) sites. This proves the compressed length bound.

## Reproduction and limit

Run the following command with SymPy installed.

    python3 -B 04-computation/experiments/chan_pak_area_residue_pulses.py

The checker exhausts all four-letter inputs through width eight
for the prefix repair, conditional counts and reversible code. It
verifies the matrices, both filters and finite digit controls. For the direct version it actually reads both extended words
modulo the specified modulus at prime powers and mixed moduli, and
checks zero area. The function `compressed(w,m,target)` returns the
suffix length and a list of zero-based positions of the nonzero
letters with their values. It evaluates the two actual transition
products again, skipping runs of zeros using powers of \(Z\)
independently of the swap formulas. The fixed and varied tests
include \(m=17,119,2295,87360,65537,1010625\). For the last case
the suffix has length 129,638,880,064 but only 12,853 nonzero sites.
Five extra tests use unbalanced words,
including both signs of area, with target 61 modulo 1530. These examples
give no length optimality claim for the residue suffix.

**OPEN.** To convert \(H\equiv T\bmod m\) into \(H=T\) it would
suffice to control \(|H-T|<m\) on this same word. The length cost
here moves the absolute scale exponentially in the number of extra
sites. The [three-tenths window](chan-pak-two-root-window.md) uses
different cores. Neither estimate supplies the joint inequality.
