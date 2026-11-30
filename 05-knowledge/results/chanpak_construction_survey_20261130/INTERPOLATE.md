# Reversing a two-edge path transports the midpoint at fixed gain

**PROVED with finite coefficients.** The aligned [padded four-site construction](FLANKS.md) and [five-site construction](CYCLES.md) have the same two marked receivers $A,D$ at labels 5 and 6. Write $a=H(A), b=P_2(A), c=H(D), d=P_2(D)$ with nonempty ordered two-path covers. Both flip the physical arc $1\to0$ to $0\to1$, with signed half-gain
$$g_0=a(c+d)-bc.$$
Every corner considered in the following local trade has precisely the same labelled Hamilton cycles. Their quotient ordering is
$$5,1,3,6,4,0,2,5.$$
Each receiver occurs once, so there are $ac$ labelled cycles.

## The two incident edits

Start with the five-site rows and contacts $(26,16)$ in [CYCLES](CYCLES.md), with the physical flip specified separately. In this context, called mask zero, reverse the following eight arcs from their orientation there to the orientations shown:
$$
(3,2),(3,5),(4,2),(4,5),(6,0),(6,1),(6,2),(6,5).
$$
This gives mask 1014. It has the same path count polynomials as mask zero on both sides of the physical flip. From 1014, reverse $2\to1$ when $x=1$, and reverse $1\to4$ when $y=1$. In particular $(x,y)=(1,1)$ reverses the directed two-edge path $2\to1\to4$ and gives the padded four-site host. Each row below includes both orientations of the physical flip. The four coefficients specify $H_{\rm before}$ on $(ac,bc,ad,bd)$.

| $(x,y)$ | Mask | Before | Signed half-gain |
|---|---:|---|---|
| $(0,0)$ | 1014 | $(37,22,13,8)$ | $g_0$ |
| $(1,0)$ | 1015 | $(27,23,9,8)$ | $g_0+ac$ |
| $(0,1)$ | 1022 | $(33,18,14,8)$ | $g_0-ac$ |
| $(1,1)$ | 1023 | $(25,19,10,8)$ | $g_0$ |

Every entry follows by counting the compressed path and cyclic orders as in [the cut proof](CYCLES.md). In the entire eight-tournament cube the only cyclic skeleton is the displayed cycle. Neither order of the two incident edits can give an intermediate context of identical gain, although both preserve every labelled Hamilton cycle throughout. The initial and final midpoints differ by $12ac+3bc+3ad$. This supplies a local reason that the same Farey neighbours place an ordinary gain of two at two different midpoints.

**FINITE-EXACT classification at fixed labels.** The 7 cycle arcs and the flipped pair occupy 8 of the 21 pairs. Exhaust the other 13 binary choices. A context passes the gain test when its entire signed difference in the ordered nonempty path-cover basis is $2g_0$. It passes the cycle test when both physical orientations have only the displayed cyclic skeleton, with one visit to each port. Distinct nonzero run counts are independent when tested on transitive receivers, by triangular inversion in the two widths.

| Allowed exterior choices | Contexts | Gain test | Cycle test | Both | Midpoint polynomials passing both |
|---|---:|---:|---:|---:|---:|
| Ten orientations differing between the aligned templates | 1024 | 5 | 10 | 3 | 2 |
| All thirteen free orientations | 8192 | 6 | 20 | 3 | 2 |

The three successful masks are 0, 1014 and 1023 in both searches. None are adjacent in the single-arc context graph. Masks 1014 and 1023 differ on just the two incident edges above. The exact bit order, starting at the least significant bit, is
$$
(1,2),(3,2),(3,5),(4,1),(4,2),(4,5),(6,0),(6,1),(6,2),(6,5),
(0,3),(4,3),(5,0).
$$
A set bit selects the displayed orientation. When receivers interact in the opposite order, the enumeration reverses the order of the two port visits allowed in each old-vertex gap. This census leaves other cyclic orderings and choices of marked arc or receiver positions open.

## Exact width-59 search, including accidental gains

**FINITE-EXACT.** Specialize both receivers to the transitive tournament of width 59, and write $E=2^{60}(2^{61}-1)$. The 8192 aligned hosts now have 123 actual vertices per endpoint. Of these hosts, 25 have a gain of absolute value two at this width. They give 12 distinct midpoints. Just three of the 25 preserve the specified unique cycle. Across all 16,384 endpoint readings with arbitrary gain, neither $E-1$ nor $E+1$ occurs. Thus the endpoint obstruction appears before imposing unit gain. The sole nearest unit-gain midpoint is mask 1023 at $E-2^{59}$. The next two are masks 0 and 1014 at $E+5\cdot2^{59}$. Even allowing the gain to vary within all 20 cycle-test survivors, mask 1023 is uniquely closest. The script prints every midpoint and half-gain in those 20 contexts and groups every unit-gain witness by its target error.

**PROVED with the finite spectrum.** Let both transitive widths now equal $w$ and the target be $E_{w+2}=8\cdot4^w-2\cdot2^w$. The same mask 1023 is uniquely closest among gain-two hosts for all sufficiently large $w$, at error $2^w$. Indeed replacing each two-port path-cover monomial by a sum of $(ij)^w$ gives an exact exponential polynomial with positive integral bases. Each of the 25 width-59 unit differences simplifies identically to its signed constant $\pm2$. A fixed polynomial outside that list can take $\pm2$ only finitely often, by its largest nonzero exponential term or its different constant value. Finiteness of the 8192 hosts makes the exceptional width set finite. Among the twelve midpoint polynomials the only leading terms with base at most four are $8\cdot4^w+3\cdot2^w$, $8\cdot4^w-3\cdot2^w$, and $12\cdot4^w+2$. Only mask 1023 has the negative correction. No numerical threshold for the eventual assertion is needed.

## A third receiver on vertex 3

**PROVED with finite coefficients.** In masks 1014 and 1023 replace vertex 3 by any nonempty receiver $S$ with inherited contacts. Put $z=H(S)$ and $t=P_2(S)$. Both masks now have the identical signed half-gain
$$
 g=z\,g_0+t\,a(2c+d).
$$
The four physical endpoints share the same $acz$ labelled cycles. The before-height of mask 1014 on the four products $(ac,bc,ad,bd)$ has coefficient vector
$$
 z(37,22,13,8)+t(25,16,13,8);
$$
mask 1023 has vector
$$
 z(25,19,10,8)+t(19,16,10,8).
$$
Thus the midpoint transport acquires the freely substituted contribution $t(6ac+3ad)$ in addition to $z(12ac+3bc+3ad)$. The gain must be retuned if a prescribed value is required.

For the proof, the three marked sites $3,6,5$ form a transitive tournament in that order. Between two fixed old vertices any subset of these sites may occur in precisely one order. Enumerating these eight possible subsequences in each gap gives the displayed trivariate coefficients and no higher-visit terms. In the sole cyclic skeleton all three sites occur once. The same computation distinguishes the two neighbouring candidate sites for $S$. At site 2 the two signed *full* gains differ by $-act$, and at site 4 they differ by $+act$, in mask order 1014 minus 1023. A chain of width two already distinguishes both.

For transitive $A,D,S$ of positive widths $u,v,w$, the half-gain becomes
$$
                 g=2^v(2^w-1)-2^u+1 .
$$
All unit-gain solutions fall on two rays. At $g=1$ the odd part forces $w=1$ and $u=v$. At $g=-1$ one has $u\ge2$, and the 2-adic valuation of $2^u-2$ forces $v=1$ and $u=w+1$. Substitution gives the two midpoint pairs in mask order:

| Widths | Midpoint at 1014 | Midpoint at 1023 |
|---|---:|---:|
| $w=1,\ u=v,\ X=2^u$ | $8X^2+3X$ | $8X^2-3X$ |
| $v=1,\ u=w+1,\ X=2^w$ | $32X^2-27X+6$ | $32X^2-39X+12$ |

For example, at $w=2$ on the second ray, the same marked flip yields the pairs $409,411$ and $367,369$, each sharing its unique Hamilton cycle with all four endpoints. For $w\ge3$ those midpoints are 6 and 4 modulo 8. This construction gives exact unit-gain selection at arbitrary widths. The prescribed exponent-61 midpoint remains open for three unrestricted receivers.

Run the [finite coefficient and context enumeration](INTERPOLATE.py) from this directory with the command below.

~~~sh
python3 -B INTERPOLATE.py
~~~
