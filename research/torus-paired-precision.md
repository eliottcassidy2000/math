# A physical paired average with both register congruences at depth three

**PROVED with FINITE-EXACT inputs.** Fix any short return word at
normalized address 23 modulo 27, any odd $N$, positive $K$, and
depth $d\ge0$. There is a physical Fano average from three old
41-seed inputs to the [replacement core](torus-paired-surgery.md)
satisfying
$$
 H\equiv N\pmod{54K},\qquad H_i\equiv N\pmod{54},\qquad
 U_i=\frac{h_i-1}{2}\equiv0\pmod{27},\qquad
 u_i\equiv u\pmod{27}.
$$
Here $h_i,u_i$ are measured just before MK. The child has those
same register congruences. All four boards have exact sevenfold
partners and can themselves be given $d$ further levels of
physical Fano averages using $O(1+d+\log K)$ preparation sites.
The congruences above are imposed at the four initial boards.
This realizes the extra $U_i$ constraint from the
[integer averaging argument](torus-fano-stopping.md#5-inverting-the-counts)
at $j=3$. Arbitrary exact equality $H=N$ remains **OPEN**.

## Starting with equal residues in both registers

Use width 24 and the following four addresses with the indicated
cores. In the first row the first two P edits are absorbed by
the replacement as in the [paired construction](torus-paired-surgery.md).
The last bit is zero, so $e=0$. In each row $g=13$.

| core | address | $h$ | $u$ |
|---|---:|---:|---:|
| new | 4119480 | 331551527 | 1350294196 |
| old | 4740888 | 382754813 | 1354505494 |
| old | 5575680 | 457160873 | 1375596382 |
| old | 1965570 | 154738895 | 1320780712 |

The search used width 23 before a final common zero. Bucket
addresses by reversal modulo 189 and height modulo 189. Given
a proposed child, take two old parents with its reversal residue
and height offsets $162,135\bmod189$, hence $1,2\bmod7$ and
zero modulo 27. The sum rule determines the third reversal.
It suffices to check the four displayed witnesses directly.

The three lower rows average to the first. Their $h$ offsets are
$1,2,4\bmod7$ and vanish modulo 54. Their $u$ offsets vanish
modulo 189. The latter is $7\cdot27$, so every common binary
suffix preserves all these properties by the two-register formula
$(\Delta h,\Delta u)\mapsto(\Delta h+y\Delta u,2^l\Delta u)$
for an $l$-bit suffix $y$. Hence every allowed return gives
the stated Fano offsets and congruence of heights modulo 54.

## Recursive levels before controlling the answer

To add each further level use the [ten-bit replacement](torus-fano-stopping.md#3-a-physical-recursive-replacement)
in a fresh group of 15 bits. Choose its three control bits for
the 41 preparation. The lower reversal residue modulo seven is
the same in all four rows because their free registers agree
modulo seven and the coefficient of reversal is $-13$.
The new core changes $h$ by 28 and keeps the same $u$. Thus the
same control bits work on all four rows. Earlier replacements
leave this reversal residue unchanged. End each group in zero.
All four rows can be branched in the same order. The additional
suffix chosen next can follow all of these groups unchanged.
The child's free register remains a unit modulo 13, starting
at $4\bmod13$ and doubling at each site modulo 13.

Take $M=27K$ and write $A=1+2b,B=1+3b$ as before. The
[character argument](torus-paired-surgery.md#a-modular-stopping-result-with-a-physical-center)
applies to the child after the groups, since it uses only $e=0$,
$g=13$, even $u$ and $13\nmid u$. For evenness of $u$ the final
zero suffices. It allows any prescribed $(U',u')\bmod M$
at any sufficiently large suffix width $l\ge C\log(2M)$, subject
only to $u'\equiv2^l u\bmod(13,M)$. To impose the answer, solve
$$
                27A v+B u'\equiv (N-A)/2\pmod M.
$$
Because $(27A,B)=1$ this first fixes $u'$ modulo $(27A,M)$.
That prescription is compatible with the extra condition at
13 since $13\nmid A$. Then choose $v$ and impose $U'=27v$.
The resulting child and three parents have all the claimed
congruences and remain an exact paired average.

When $(K,39)=1$ the preparation can even be made independently
of the return. Use the same $U'\equiv0\bmod27$, with
$u'\bmod27$ chosen for the target there since $A,B$ are fixed
modulo 27. Independently impose $h'\equiv3N\bmod2K$ and
$u'\equiv-N\bmod K$, making the slope zero modulo $2K$.
If also $1597\nmid K$, one can additionally impose
$h'\equiv1,u'\equiv0\bmod1597$, so that the
[five-block coverage](torus-fano-stopping.md#3a-a-finite-stopping-result-modulo-the-moore-label-prime)
gives all child residues modulo 1597 at every compatible full
ternary address of length at least five.

## Exact stops

Append the seven low-first bits of 61 directly to the table.
The child becomes $(h,u)=(82699496911,172837655866)$.
Each of the four first registers is 1 modulo 54. These two
words of address 23 give actual prime counts.

    ABJBJ BJJBA BABJJ
    7242182725625778494775780792913823361717485446597684104550883
    ABJBJ BJJBA ABBJJ
    7242182725625810990527092826153393721819639651442145694542307

Their difference is $42D Q^2$ with $D=1202424929018$ and
$Q=25366448111847648$. For each prime $p$ both $p$ and $7p$
are excluded from all single old inputs at the prescribed
address over all widths and depths at least three. The
[replay](../04-computation/experiments/torus_paired_precision.py)
uses the same complete linear-register inversion and Lucas
certificates as the [first surgery](torus-paired-surgery.md).
Run `python3 -B 04-computation/experiments/torus_paired_precision.py`
to reproduce the [output](../04-computation/experiments/torus_paired_precision.txt).
