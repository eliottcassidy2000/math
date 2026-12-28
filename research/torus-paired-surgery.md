# A physical Fano average outside both binary seed families

**PROVED with FINITE-EXACT seeds.** Replace the first two edits of
the 41-path preparation by a different rooted core. This realizes
the paired register average of three ordinary 41-seed preparations.
A common binary suffix is free. The resulting register pair is
absent from either of the [two old families](torus-fano-stopping.md)
at every width. For two primes connected by the last-block swap
we can even exclude all old scalar hits, including the sevenfold
targets, for all allowed words of every length at least three.

For any odd target $N$ and any positive integer $K$ coprime to 13,
**one** physical paired average in this new family gives
$H\equiv N\bmod 2K$ simultaneously on all the short return words
at normalized address 23 modulo 27. Its three old inputs agree
with $H$ modulo 54 and have Fano offsets modulo seven. For general
$K$ the same result holds for each fixed return word separately.
A determinant obstructs increasing the **common input** congruence
arbitrarily in this construction. An arbitrary prescribed exact
hit is **OPEN**.

## Replace a core and preserve three registers

Use the [rooted registers](torus-return-heights.md) $h,e,u,g$,
the path count, paths ending at the mark, paths with entrance to
the mark free, and paths after deleting the mark. A sink P sends
them to $(h,0,2u,g)$. A new vertex K beating only the mark sends
them to $(h-e+u,g,2u-g,g)$. The old pair of 41-path preparations
uses multipliers $f=1,7$ on $(41,13,41,13)$. Now take the following
two strong boards in outmask convention with zero-based marks.

| outmasks | mark | registers |
|---|---:|---|
| 106 124 89 48 97 68 8 | 0 | $(69,4,164,13)$ |
| 414 492 504 48 482 449 393 264 8 | 5 | $7(69,4,164,13)$ |

The old preparations begin with a sink, followed by $m$ low-first
bits of $x$ using P for zero and K for one. When $4\mid x$, the
first three edits are PPP. Substitute the new core and just one P.
The old and new registers at that point are
$$
       f(41,0,328,13),\qquad f(69,0,328,13).
$$
The difference is supported on $h$ alone. Every common binary
continuation preserves it exactly. If the second low bit had been
one, the extra cost in $e$ would leave a difference of $24f$.

After the binary part and before the edits MK, write $h,u$ for
the two registers of interest on the unscaled board. On the new
core, for $m\ge2$, $0\le x<2^m$, $4\mid x$, they are
$$
 h=69+82x-13P(x),\qquad u=82\cdot2^m-13R_m(x).
$$
Here $R_m$ reverses the $m$ bits and the [binary statistic](torus-fano-stopping.md#2-exact-input-and-the-swap)
is $P(x)=\sum_{i<j}x_ix_j(2^{j-i-1}+[j=i+1])$.
The old 41 formula uses 41 instead of 69. For the other seed
the constants 41 and 82 become 29 and 62. Their $u$ ranges sit in
$[69,82]2^m$ and $[49,62]2^m$ respectively. All these intervals
are disjoint as the type and width vary. Within the chosen interval
$u$ determines $x$ by reversal. Thus the new register pair is
never an old pair. This argument survives any binary suffix.

After MK and the return with coefficient $b$ the height is
$H=Ah+2Bu=L+bD$ with
$$
 A=1+2b,\qquad B=1+3b,\qquad L=h+2u,\qquad D=2h+6u.
$$
The substitution changes $H$ by $28A$. Every corresponding scaled
height is $7H$ since the updates are linear. The initial boards
are strong, and MK restores strong connectivity after adjoining
the binary tape as in the [old construction](torus-fano-stopping.md).
The short letters maintain it. In each letter any earlier site
of the letter beats the final M vertex apart from the current
mark, which can reach it through an old nonmarked site or the
final K. M returns to its mark. For the short letters jMK,
PKPKKMK and VPPKMMMK, the original core reaches the first new
sites from its nonmarked vertices, and successive M vertices beat
the immediately preceding marks.

## A new paired average

Use $m=35$ and $x=t+56\cdot2^{17}$ with the following values.
All rows have $e=0$ and $g=13$.

| core | $t$ | $h$ | $u$ |
|---|---:|---:|---:|
| new | 64884 | 589625153 | 2735934164992 |
| old | 20712 | 594969277 | 2777298915328 |
| old | 93468 | 588138875 | 2718543794176 |
| old | 81468 | 585767307 | 2711959785472 |

The last three rows average to the first in all four registers.
One way to find such a table is to work first at width 17, search
for three reversals summing to three times the child's reversal,
then test the height equation with a surplus of $3\cdot28$.
Choose the reversals in the same class modulo 21. That choice
makes each difference $\Delta u$ divisible by 21 even after
extension. Here $\Delta$ always means old input minus new child.
The three $\Delta h$ are $2,4,1\bmod7$. Since $7\mid b$ and
$21\mid\Delta u$, these same offsets hold on $H$ after every
common binary suffix and short return. All averages remain exact
by linearity, including the sevenfold averages.

The return address $b/2\equiv23\bmod27$ implies
$A\equiv12,B\equiv4\bmod27$. For the table we have
$12\Delta h+8\Delta u\equiv0\bmod27$. For a common additional
suffix $y$ of $l$ bits the new unscaled registers of each row are
$$
 h'=h+uy-13P(y),\qquad u'=2^l u-13 R_l(y).
$$
The offsets become $(\Delta h+y\Delta u,2^l\Delta u)$.
Thus all three inputs agree with the child modulo 54 if $l$ is
even and
$$
                      y\equiv(2^l-1)/3\pmod3.                 \tag{1}
$$
Indeed the change in the offset modulo 27 is
$(12y+8(2^l-1))\Delta u$, and all heights are odd.

## A modular stopping result with a physical center

For fixed large $l$, write $U=(h'-1)/2$. Given any $M\ge1$,
once $l\ge C\log(2M)$, the attainable pairs $(U,u')\bmod M$
for the child are exactly those satisfying
$$
                       u'\equiv2^l u\pmod{(13,M)}.            \tag{2}
$$
For a proof, test a character $\exp(2\pi i(\alpha U+\beta u'))$
with $\alpha,\beta$ of denominators dividing $M$. If $13\alpha$
is nonintegral the [mixed digit estimate (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli)
for $-P(y)/2$ with arbitrary unary phases bounds the mean by
$2^{-c l}$. If $\alpha$ has order 13 the bit coefficients are
$t_i=\alpha(u/2)2^i-13\beta 2^{l-1-i}$. The differences
$2t_{i+1}-t_i$ have order 13 since $u\equiv2\bmod13$.
One distance to an integer in each disjoint pair is at least
$1/39$, so the cosine product again saves an exponential factor.
If $\alpha=0$ modulo one, summing over the entire reversed word
gives a bound $M/2^l$ unless $13\beta$ is integral. The remaining
characters impose exactly (2). Fourier inversion proves positivity
on each allowed pair by choosing $C$ large enough that the total
of the at most $M^2$ other bounds is below one.

Now take $M=3K$. We will prescribe $u'\equiv-N\bmod3$. With $l$
even we have $R_l(y)\equiv-y\bmod3$, so $u'\equiv1+y\bmod3$.
The right side of (1) runs through $0,1,2$ as $l$ runs through
$0,2,4\bmod6$. Choose that class first to make (1) automatic.

* If $13\nmid K$, prescribe $h'\equiv3N\bmod 2M$ and
  $u'\equiv-N\bmod M$. This is possible by (2). It gives
  $L'\equiv N,D'\equiv0\bmod 2M$ simultaneously for every return.
  When also $1597\nmid K$, impose $h'\equiv1,u'\equiv0\bmod1597$
  by enlarging the modulus in (2) by 1597. Then $D'$ is a unit
  there. For every prescribed full compatible ternary address of
  length $j\ge5$, the [five-block result](torus-fano-stopping.md#3a-a-finite-stopping-result-modulo-the-moore-label-prime)
  gives at least $29\cdot10^{j-5}$ words achieving any additional
  residue for the child modulo 1597.
* Otherwise fix a word and solve
  $A U+B u'\equiv(N-A)/2\bmod M$. Since $3A-2B=1$, the required
  class of $u'$ modulo $(A,M)$ is unique and equals $-N$ modulo
  three. It can satisfy (2) because $13\nmid A$ at this address.
  The remaining linear congruence in $U$ is solvable, giving the
  result for this word.

The number of extra binary sites is $O(\log(2K))$ in each case.
In the first case the same input suffices before the choice of
word. Every sevenfold height has the identical quotient when both
the answer and modulus are scaled by seven.

**Boundary.** If all three old input heights agree with the child
modulo an odd integer $d$, then $d$ divides
$$
              3^3\cdot19\cdot321311.
$$
Indeed the first two difference rows in the displayed table have
determinant $-2^{21}3^3\cdot7\cdot13\cdot19\cdot321311$.
They annihilate the column $(A,Ay+2B\cdot2^l)$ modulo $d$.
This column is primitive since $A$ is odd and coprime to $B$.
The adjugate therefore forces $d$ to divide the determinant.
Seven is impossible by the Fano offsets. Thirteen is impossible
since $13\mid\Delta u$, $13\nmid A$ and the first $\Delta h$ is
nonzero modulo 13. Thus growth of the modulus at the physical
child does not keep all parents in the same growing residue class.

## Two exact prime hits and a global exclusion for the old inputs

For the displayed table without extra suffix, $D=16416784240258$
is $1582\bmod1597$. The following two chronological return words
at address 23 give the primes below.

    AJBJB JBBJA BAJBJ
    98877984264541448919959433636136328609333559733155129800151497
    AJBJB JBBJA ABJBJ
    98877984264541892586524505944709034552556457090490801201783241

They differ by $42D Q^2$ with $Q=25366448111847648$.
The same swap works in the three old inputs with their own scales,
and in all four sevenfold boards. The [checker](../04-computation/experiments/torus_paired_surgery.py)
uses complete Lucas certificates and direct subset counts on the
seed boards.

For each of these primes $p$ and each $N=p,7p$, **no unscaled
old input** with any width and any address-23 word of length at
least three attains $N$. Indeed the one-block coefficients all
exceed $Q/3$, so at length four or greater $A>2Q^4/3>N$.
At length three enumerate the 1000 words and for each enumerate
$$
            h\equiv A^{-1}N\pmod{2B},\qquad
            1\le h\le N/(A+2B),\qquad u=(N-Ah)/(2B).
$$
These necessary conditions use $u\ge h$ and $(A,2B)=1$.
Only the indicated word and corresponding child pair survive,
scaled by seven for $N=7p$. Test either old core with all
$49\cdot2^m\le u$ by recovering $R_m(x)$ and testing $h$.
There is no solution. An old sevenfold hit on $7p$ would require
a base hit on $p$, also excluded.

This proves that the surgery supplies genuine new physical stops.
It leaves the common integer quotient uncontrolled at a general
prescribed prime. Reproduce the [finite certificates](../04-computation/experiments/torus_paired_surgery.txt)
with `python3 -B 04-computation/experiments/torus_paired_surgery.py`.
