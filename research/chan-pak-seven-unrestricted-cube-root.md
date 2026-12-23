# Removing the restriction at seven in the simultaneous cube-root window

**PROVED using a finite profile and two placement lemmas.** There are absolute $C,\delta>0$ such that for all sufficiently large $X$, every integer $1\le M\le X^\delta$ and every odd $z$, there are strong tournaments with ordinary Hamilton path counts
$$
                         p,\quad p+2,\quad 7p,
 \qquad p\equiv z\pmod{4M},\qquad |p-X|\ll M^C X^{1/3}.         \tag{1}
$$
One may require $p,p+2$ both above or both below $X$. The first two boards have the same vertices and differ by **at most three arcs**. Orders are $O(\log X)$. There is no primality assumption on $p$ and no exclusion for $7\mid M$.

This combines the [four marked integers, (3)](chan-pak-remarking-23-and-seven.md#the-four-integers-to-keep) and the concurrent [contact squares, sections 2, 3 and 7](chan-pak-23-pollock-contact-squares.md#7-a-cube-root-window-with-an-exact-sevenfold-companion). The earlier single-arc version with the two cores A and B still gives the sharper edit bound under its residue hypothesis. Its second branch gives only $5\bmod 7$. Here we change the branch.

## A second interval with no fixed residue

A core consists of an ordinary tournament and a mask recording the vertices beaten by the distinguished vertex $b$. Recall the profile $(h,t,\alpha,k)$ where $t$ denotes $L$ from the four-integer formula. For any binary prefix of value $n$, if $\alpha=0$ the height is
$$
               k+(h+t)n-hP(n),\qquad
 P(0)=0,\quad P(2q+j)=P(q)+j(q+(q\bmod 2))
$$
for $j=0,1$. The common prefix beats the ordinary core. The bits give the wins of $b$ on the prefix, most significant first.

Use these additional outneighbor masks and tags, numbered from zero.

| core | ordinary rows | tags | $(h,t,\alpha,k)$ |
|---|---|---:|---|
| C | 254,156,248,48,224,66,138,40 | 126 | 91,557,0,315 |
| C plus | 254,148,248,114,224,194,130,8 | 126 | 91,557,0,317 |
| C7 | 1022,988,888,944,864,450,648,788,576,32 | 1006 | 637,3899,0,2205 |

The changed pairs are $(1,3),(3,6),(5,7)$. The scale factor to C7 is seven on **every** coordinate. Hence for every $n$ the three heights are exactly
$$
                 p=315+648n-91P(n),\qquad p+2,\qquad7p .         \tag{2}
$$
The three edits in C jointly keep the path count after deleting $b$ and the two endpoint counts fixed. No statement is made about the intermediate boards. For $n>0$ use the unpadded prefix. Each core vertex reaches an untagged vertex and then $b$, which beats the first site. Thus the boards are strong.

For A from the earlier note $(h,t,k)=(29,91,49)$. For C use $(91,557,315)$. Despite the factor seven in the new $h$, the slope $648$ is a unit modulo 91. The new scale interval after a factor eight fits exactly where needed:
$$
 \frac{91^2}{29}
 <\frac{557^2}{8\cdot91}
 <\frac{120^2}{29}
 <2\frac{91^2}{29}
 <\frac{648^2}{8\cdot91}.                                      \tag{3}
$$
The two intervals $[t^2/h,(h+t)^2/h]$, translated by powers of two, therefore cover every positive scale even after a small fixed shrinkage.

## Applying the placement lemmas

Choose the profile and $j$ with $X/2^j$ inside the shrunk interval. Set $w=\lceil j/2\rceil$, $m=2^w$, $c=1$ for even $j$ and $2$ for odd $j$, so $m^2/c=2^j$. By [the two-scale construction](chan-pak-23-pollock-contact-squares.md#2-two-scales-of-binary-approximation), the interval margin gives a positive address $n\asymp X$ with error $O(X^{1/3})$. Its central palindrome allows changing $d$ reflected pairs at depths $4,\ldots,d+3$ and the innermost pair, at cost $O(2^d X^{1/3}+2^{2d})$. Here $d$ can be any sufficiently small constant times $\log X$. The offset $k$ and parity coefficient do not enter the margin.

Use the innermost pair to match $z\bmod4$ since both $h$'s are odd. By [the paired digit formula (4)](chan-pak-23-pollock-contact-squares.md#3-prescribing-the-residue-on-the-same-near-target-pair), the remaining change divided by four is
$$
       h\big(-P(v)/2-2^{8+c-3}v^2\big)+\sum_i l_i v_i
$$
in $d$ free binary digits of $v$. For every character with conductor $Q\mid M$ and $Q\nmid h$, the [mixed-modulus estimate (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli) applies at $Q/\gcd(Q,h)>1$ with arbitrary linear twists. This gives exponential decay in $d$ once $d\gg\log(2M)$.

For a nontrivial $Q\mid h$ only the linear part survives. Its coefficients modulo $Q$ are
$$
 (h+t)(2^{w+4+i}+2^{w-c-4-i})/4 .
$$
Both slopes are units. Two consecutive vanishing coefficients would imply $2^{8+c+2i}\equiv-1$ and $4\cdot 2^{8+c+2i}\equiv-1\bmod Q$, hence $Q\mid3$. This is impossible for $Q>1$ dividing 29 or 91. The remaining finite list of character averages therefore decays exponentially, since at least $\lfloor d/2\rfloor$ nonconstant bit factors have modulus bounded away from one. This is the step that removes the residue exception.

Fourier inversion with $d=\lceil C_0\log_2(2M)\rceil$ gives a positive count in every requested class. Take $\delta$ small enough for the band to fit and the displacement to be $o(X)$. For either side apply the argument to a target shifted by a sufficiently large constant times $M^C X^{1/3}$ in the desired direction, with enough band margin for the shifted target. This proves (1).

## A different trade gives five readings at each address

**PROVED with a finite table.** Exact simultaneous neighbors at both heights are possible at an unrestricted binary address in another family. One can even evaluate a fifth count:
$$
        q,\quad q+2,\quad7q,\quad7q+2,\quad7(q+2)+2,
        \qquad q=25+60n-15P(n).                                 \tag{4}
$$
Every row below has $(h,t,\alpha)=(15,45,0)$ for the first two or $(105,315,0)$ for the remaining three. The first edit is a single reversal at $(1,4)$. The last three readings use different cores.

| $k$ | rows | tags |
|---:|---|---:|
| 25 | 126,84,120,114,96,2,32 | 122 |
| 27 | 126,68,120,114,98,2,32 | 122 |
| 175 | 1022,948,1016,1010,992,192,898,768,544,32 | 1018 |
| 177 | 510,492,504,48,482,448,136,264,72 | 508 |
| 191 | 510,444,504,80,480,456,386,264,8 | 508 |

The common factor five in $q$ is compulsory. In particular these five readings do not give a prime family. The [two synchronized runs](chan-pak-contact-flip-family.md#two-independently-variable-runs-of-zeros) avoid this particular price at much sparser addresses. Formula (3) of the [marked-vertex argument](chan-pak-remarking-23-and-seven.md) extends (4) to arbitrary left tournaments with each additive two multiplied by their ordinary path count.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_seven_unrestricted_cube_root.py`. The [checker](../04-computation/experiments/chan_pak_seven_unrestricted_cube_root.py) counts paths by subset and final vertex for all the new profiles. It checks (3), 768 unadjusted placements at $X=(256+j)2^{192}$, $0\le j<768$, and one central digit band for each of A and C with $c=1,2$. With 18 reflected pairs plus the innermost pair, **all 5,278 odd classes modulo $4\cdot7\cdot13\cdot29=10,556$** occur in each of those four bands. These are exact finite tests. The uniform statement (1) uses the estimates above.

**OPEN.** For a prescribed odd integer $T$, $p\equiv T\bmod 4M$ and $|p-T|<4M$ would force $p=T$. Neither the $M^C$ loss in (1) nor the $X^{1/3}$ placement term supplies that inequality. Even if $M$ could be taken large at no cost, (1) with its current quantifiers would still have to be strengthened. Both A and C alone, even together, miss 61. The earlier [61 and 427 profiles](chan-pak-remarking-23-and-seven.md#simultaneous-ordinary-counts) do supply that instance. Chan–Pak remains open here.

## How many of the ordinary integers can this reach?

**PROVED.** The unrestricted residue result and a large deficit in exact heights coexist. Fix $\epsilon>0$. For $X^{1/2+\epsilon}\le W\le X$, fix any odd class $z\bmod 2M$, with $1\le M\le X^{\delta_\epsilon}$ for a sufficiently small $\delta_\epsilon>0$. Among odd integers of that class in $(X,X+W]$, the proportion realized as the **lower** count by A or C is at most
$$
 2\left(\frac{\log(120/91)}{29}+\frac{\log(648/557)}{91}\right)+o(1)
                 =0.0224039\ldots+o(1).                        \tag{5}
$$
The error is uniform over those windows and residues. This is an upper bound on distinct targets. The asymptotic **equality** is for presentations, counting each address in each family once. In particular it makes no assertion about the proportion of primes represented.

Here is the general form. For any fixed positive integers $h,t$ with $h$ odd and $\gcd(h,t)=1$, and fixed integers $k,\alpha$ giving only odd values
$$
 F(n)=k+(h+t)n-hP(n)-\alpha(n\bmod2),\qquad n\ge0,
$$
the number of addresses satisfying $X<F(n)\le X+W$ and $F(n)\equiv z\bmod 2M$ is
$$
          (1+o(1))\,\frac W M\,\frac{\log((h+t)/t)}h .          \tag{6}
$$
This uses the bit reversal behind the [product limit for the one-apex count](chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md). Keep the low bits fixed to control real height, and use a consecutive band higher up for the residue. These are different uses of the same bits from the paired construction above.

**Proof.** Write $R(n)=\sum_{i\ge0}n_i2^{-i-1}$ with $n_i$ the bit at $2^i$. The [binary product estimate](chan-pak-23-pollock-contact-squares.md#2-two-scales-of-binary-approximation) gives $P(n)=nR(n)+O(\log(2+n))$. Take a power of two $J\asymp\sqrt X$ and write $n=Ju+b$, $0\le b<J$. For all addresses in the window, $n=O(X)$ since $P(n)\le n$. Hence
$$
 F(n)=J u\,s_b+O(\sqrt X),\qquad s_b=t+h-hR(b)\ge t,
$$
using $R(n)=R(b)+R(u)/J$. The same estimate holds in the approximating range $Ju\,s_b\in(X,X+W]$. For each $b$ the actual admissible $u$ differ from the integer interval given by this last condition by at most $O(1)$ boundary candidates, irrespective of residue. Its length $N_b=W/(J s_b)+O(1)$ is $\gg X^\epsilon$.

On any aligned block of $m$ free bits of $u$, count the class of $(F(n)-z)/2$ modulo $M$. For nontrivial characters reduced to conductor $Q$, if $Q\nmid h$ use [the mixed-modulus estimate (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli) at $Q/\gcd(Q,h)$ with the linear twist. If $Q\mid h$ the nonlinear part vanishes. The slope $(h+t)J/2$ is a unit modulo $Q$ since $Q$ is odd and $\gcd(h,t)=1$. Summing the remaining geometric progression costs at most $Q/2^m$ in normalized magnitude.

Partition the interval of $u$ into aligned blocks of common length $2^m\asymp X^{\epsilon/2}$ with two possible end fragments. Discarding or including the fragments changes the count by $O(X^{\epsilon/2})$. Fourier inversion on all full blocks gives
$$
 \frac{N_b}{M}+O\left(X^{\epsilon/2}+N_b(2^{-cm}+M2^{-m})\right).
$$
Taking $\delta_\epsilon$ small makes the error $o(N_b/M)$ and ensures $m\gg\log(2M)$ with the required constant. Now $R(b)$ runs through $0,1/J,\ldots,(J-1)/J$ exactly once, so the mean of $1/s_b$ tends to
$$
                 \int_0^1 \frac{dr}{t+h-hr}
                      =\frac{\log((h+t)/t)}h .
$$
This gives (6). Divide the sum of the two counts by $W/(2M)+O(1)$ to get (5).

**Consequence for the proposed exact decoder.** Any finite menu of such coprime profiles covering every sufficiently large odd integer must satisfy
$$
               \sum_{\text{profiles}}\frac{\log(1+h/t)}h\ \ge\ \frac12 .
$$
This necessary inequality counts even colliding presentations separately. Adding a profile obtained merely by restricting an existing address to a subfamily cannot increase the union. The menu condition is for all odd integers, a stronger requirement than reaching the prime targets. It gives no obstruction to an unrestricted tournament construction.

**FINITE-EXACT.** In $(2^{24},2^{24}+2^{22}]$ the same checker finds 39,993 A presentations and 6,983 C presentations. Among the combined 46,976 there are 46,479 distinct heights. Exactly 491 heights occur twice and three occur three times.

## Which part of the construction to change

For this question the relevant moves have different effects on the ordinary count.

| Move | What survives | Where it stops |
|---|---|---|
| [Balance the original two arms](chan-pak-1021-transport.md) | Every marked gain, plus an exact doubling identity for the Pollock correction | One arithmetic ray per parity choice |
| [Choose a different distinguished vertex](chan-pak-remarking-23-and-seven.md) | The original $23\to25$ flip on every binary prefix and a sevenfold multiplier on arbitrary left blocks | The gain becomes $2H(X)$ on a general left block |
| [Delay the other apex](chan-pak-contact-flip-family.md) | Single flips at both heights and examples with three primes | The synchronized addresses are sparse |
| [Relabel letters and permute sites](chan-pak-contact-tetrahedron.md) | Three matching coefficients and overlapping windows recover the chain | Transitive ends permit no nonzero constant translation |
| [Change a single contact](chan-pak-contact-flip-count.md) | A positive coefficient counts paths flanking the mark | The [uniform moving-contact bound](chan-pak-moving-contact-bounds.md) lies below the ternary scale |
| [Choose three-level Paley trades](chan-pak-paley-nineteen-gain.md) | Independent four-letter sites on both sides, with [sharp exterior bounds at 11](chan-pak-paley-interior.md) | Four divides every gain in that class |
| [Read the desired height online](chan-pak-pollock-three-letter-limit.md) | Free use of all four output letters | A positive success fraction requires linearly many memory bits in the one-pass model |

A concrete remaining target is a collection of ordinary profiles with enough total mass in (6) and a rule to control overlaps of their exact image sets. It must change more than the order of the existing digits. A different route is an edit across the marked cut whose contribution cancels $2(H(X)-1)$ on each specific input. Neither condition follows from the local lifting theorems.
