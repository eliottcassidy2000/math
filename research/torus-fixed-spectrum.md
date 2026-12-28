# The exact local spectrum at the 359-digit free register

**PROVED with FINITE-EXACT inputs.** Vary every letter, its tags, its
position, the total order and both multiplicative factors in the
six-type language below, retaining the usual 29-seed attachment.
For the [359-digit pair](torus-curved-prefix.md#8-exact-zeros-and-a-sharp-one-unit-miss)
write $b_0$ for the right register at the attained prime and
$b_1=b_0-2K65^8$ for that at the smaller prime, $K=189\cdot1597^2$.
Keep the exact integer $V$ of that example. The spectrum in a whole
neighborhood is

$$
 \boxed{\{b':|b'-b_0|\le 2^{260}\}
       =\{b_0+j\cdot26\cdot65^{37}:-16\le j\le14,\ j\in\mathbb Z\}.}
$$

No test on the first-register residue is imposed here. Even $b'$
with a different residue is absent between $b_1$ and $b_0$.
The nearest attainable value to $b_1$ in this language remains
$b_0$. Exactly one of the 31 values matches $b_1\bmod 2K65^8$.
It gives the sharp error $e=(b_0-b_1)/(2K)=65^8$.

**OPEN.** The calculation leaves other tagged cores, other attachments
and new free registers unrestricted. It tests this particular
prescribed pair, and has no implication that the smaller prime
cannot occur as a tournament height.

## Alphabet and exact filter

Use the singleton and the seven non-singleton cores from the
[primitive-port certificate](chan-pak-primitive-port-growth.md#a-156-letter-code),
plus the two neutral cores from the
[65-letter construction](torus-full-digits.md#compact-alphabet).
Allow all their converses and all subsets of tags. In particular the
full 65-letter alphabet, its pads, the nested $J$ and both kinds
of moving binary words are contained in this language.
A body is any finite ordinal product of those letters, with
no spacing or placement restriction. Write $(g,f,P,Q)$ for
its ordinary factor, two-cover factor, tagged-start and
complementary-end readings. The projection counts after
identifying equal pairs $(P,Q)$ are

| $g$ | $f$ | Pairs |
|---:|---:|---:|
| 1 | 2 | 2 |
| 5 | 32 | 16 |
| 19 | 256 | 124 |
| 23 | 272 | 122 |
| 23 | 296 | 126 |
| 65 | 976 | 224 |

The [replay](../04-computation/experiments/torus_fixed_spectrum.py)
uses the certified factors, recording only endpoint incidences of
two-covers for the projection table. The distinct core types are
listed there in lexicographic comparison order. No path totals
are measured at tiling nodes.

Write $G,F$ for the products in a whole body. Since
$0\le Q\le F-G$ and $V=49F+13(G+Q)$, require
$$
 49F<V\le62F,\qquad Q=(V-49F)/13-G\in[0,F-G]\cap\mathbb Z.
$$
Thus, after fixing the counts of $976,272,296$, at most one
power of two can complete their product. Take the largest
power still giving $49F<V$, and discard if one of the other
tests fails. All decompositions of the extra power as
$8n_{19}+5n_5+n_1$ in the exponent must be included.
The upper bounds on the three counts are respectively 66, 82
and 80 by $49F<V$. The resulting list has **1,338,625**
inventories.

For a remaining factor with $g_{\rm rem}=a k$ and
$f_{\rm rem}=m l$, try an initial letter $(a,m,x,y)$.
Write $q$ for the remaining complementary-end reading. The
following reading is forced because $q=yk+mq_{\rm next}$.
All possible $k$ are units modulo $m$ and $0\le y\le m-a<m$, so
$$
 y=q k^{-1}\bmod m,\qquad q_{\rm next}=(q-yk)/m\in[0,l-k].
$$
This is an exact integer test. It can leave several choices for
$x$ at the same $y$.

## Real pruning without choosing any residue class

The [ordinal defect](torus-exterior-grid.md#3-replacing-the-entire-wrapped-run)
$\mathcal D=P-E_*-PQ/f$ satisfies
$$
 \left|\mathcal D_{AB}/(g_Ag_B)-\mathcal D_A/g_A-
                  \mathcal D_B/g_B\right|\le2 .
$$
Each letter has $|\mathcal D|/g\le 3f/g\le48$.
Since $F<2^{665}$ and each letter has factor at least two,
there are at most 664 letters. In the attachment,
$$
 b'-(P/F)V=29G-13G P/F+13\mathcal D_{\rm full}.
$$
Hence the absolute discrepancy is less than $10^6G$.

For a prefix with factors $h=f_{\rm pre}$ and $u=g_{\rm pre}$
and reading $P_{\rm pre}$, every continued slope $P/F$ lies
in $[P_{\rm pre}/h,(P_{\rm pre}+u)/h]$. An attainable output
in the specified interval therefore needs
$$
 -h(2^{260}+10^6G)\ \le r=hb_0-P_{\rm pre}V
             \le uV+h(2^{260}+10^6G).
$$
On appending the candidate letter above, update
$r\gets mr-uxV$, $u\gets ua$, $h\gets hm$.
The replay uses this inequality and the exact filter together
at every step. It includes all possible adjacent letter orders,
even when a core straddles a boundary of the original description.
Every path through this finite search reduces the remaining
two-cover factor by at least two at every step.

## Why the survivors are just one arithmetic progression

**FINITE-EXACT.** Exactly 48 projected sequences survive.
All have 287 singletons and 38 ordinary-65 factors, with
$F=2^{287}976^{38}$ and $G=65^{38}$. At zero-based half-open
intervals $[84,86)$, $[105,109)$ and $[116,122)$ all letters
are fully tagged. The respective numbers of fully tagged cores
are 1, 1 and 5, with the remaining positions occupied by tagged
singletons. All other projected positions are identical.
This accounts for exactly $2\cdot4\cdot6=48$ orders.

A fully tagged run has full profile
$(g,f,f-g,0,g,0,f-2g)$, so permuting that run does not change
any reading. Exactly 30 of the 38 cores have
$(P,Q)=(206,570)$. The other eight are fully tagged.
The replay checks that every realization of the former pair in
the alphabet is one of the two neutral profiles, including the
tag-preserving isomorphisms for the converses. These are
$(65,976,206,570,28,52,40)$ and the version with last entry
42. No other coordinate changes. Hence each high choice
subtracts precisely $26\cdot65^{37}$ from the first register,
regardless of position. The original point uses fourteen high
choices, yielding exactly the stated indices. In particular
two neutral choices outside the previous 28-place bank are now
available.

All the values are attained by the original arrangement with
the indicated neutral changes. They all lie in the window since
$16\cdot26\cdot65^{37}+2K65^8<2^{260}$. The factor
$26\cdot65^{37}$ exceeds twice the displacement $2K65^8$,
and $K$ is coprime to $13\cdot65$. Thus among these indices only
zero passes the original residue test. No value outside the
window can be closer.

Run the direct finite check from the repository root.

    python3 -B 04-computation/experiments/torus_fixed_spectrum.py

The [output](../04-computation/experiments/torus_fixed_spectrum.txt)
records the inventory count, projected count, arithmetic step and
minimum error. The original threshold word is the positive control.
A changed neutral site with all tags on instead preserves both
factors and violates the exact second register, while the second
prime tests the strict stopping threshold.
