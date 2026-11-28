# Collatz exit clocks and Pythagorean programming of the cubic Mills tree

2026-11-28. The even-order Neményi repair cost reads the length of an actual Collatz run in the flank address. Meanwhile the marked cubic Mills tree admits **all four odd residues mod 8 at each sufficiently large parent**, while keeping both children of each physical +2 flip. A primitive Pythagorean triangle records each child, and the +2 edge is exactly one move on the consecutive-parameter Berggren spine. Cubing between parent and child is a different operation.

Sources: [even-order apex price](../nemenyi_even_apex_price_20261128/), [six-sheet flank law and cubic seed](../nemenyi_six_sheet_stress_obstruction_20261128/), [Collatz carry clock](../chanpak_collatz_carry_clock_20261128/), [mod-eight tournament synthesis](../chanpak_mod8_synthesis_span3_20261115/), [7/9/15 and the Berggren parent](../lemoine_collatz_pythagorean_7915_20261124/), and [Pythagorean spinors and finite Collatz phases](../abc_pythagorean_fermat_half_cycles_20261127/). The shortcut convention is as in [Lagarias](https://arxiv.org/abs/math/0309224).

## 1. The repair cost and the exit clock observe different ends of the same run

Take the exact even-order chart, with addresses $x=2^a-1,\ y=2^a$, order $n=8+2a$, and fixed-apex common repair cost $D=4a+4$. The shortcut odd branch $T(x)=(3x+1)/2$ satisfies $T(x)+1=3(x+1)/2$. Thus for $0\le j\le a$,
$$
 T^j(2^a-1)=3^j2^{a-j}-1.
$$
The first $a$ shortcut input states are odd; the state at time $a$ is even, equal to $3^a-1$. Therefore $a=(n-8)/2=D/4-1$ is not just a numerical exponent: it is the exact number of input odd steps before the first even state in the left address. This does not say a tournament edit itself implements $T$.

The exit has valuation 1 for odd $a$, and $2+v_2(a)$ for even $a$. This follows by factoring $3^{2b}-1$ and noting every factor $3^{2^j b}+1$ for $j\ge1$ contributes exactly one extra 2 (for odd $b$ the first factorization has valuations 1 and 2). The resulting dictionary is:

| $a\bmod4$ | $n\bmod8$ | $D\bmod8$ | $v_2(3^a-1)$ |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 0 | 1 |
| 2 | 4 | 4 | 3 |
| 3 | 6 | 0 | 1 |
| 0 | 0 | 4 | at least 4 |

In particular $n\bmod4$ detects the repair residue $D\bmod8$ and separates shallow from deep even exits. For $a\ge3$, the initial address itself is always $7\bmod8$; the new distinction is an **exit** distinction. The unanchored distance, which becomes constant, need not retain this exit readout.

## 2. One physical arc moves one step on the Pythagorean spine

For every odd $h\ge3$, lift $h$ to the primitive triangle
$$
 P(h)=(A,B,C)=\left(h,\frac{h^2-1}{2},\frac{h^2+1}{2}\right).
$$
Its consecutive Euclid parameters are $m=(h+1)/2,n=(h-1)/2$, so $m-n=1$, $m+n=h$ as in the earlier spinor note. In particular $P(3)=(3,4,5)$. The Berggren branch $(m,n)\mapsto(2m-n,m)$ preserves $m-n=1$, so $P(h+2)$ is exactly one such step from $P(h)$. A physical one-arc $+2$ sibling pair therefore moves by one actual step on this spine. It is the **sibling** edge that is a Berggren edge, not the cubic parent-to-child jump.

The parent triangle governs the next shell width exactly:
$$
 (h+1)^3-h^3=3(B+C)+3A+1.
$$
It also exposes the Collatz run: the number of initial odd shortcut inputs from $h$ is $v_2(h+1)=1+v_2(m)$. The even leg furnishes the complementary readout $v_2(B)=v_2(h-1)+v_2(h+1)-1$. These are different measurements: for example $h=3,5\bmod8$ gives the same even-leg valuation 2 but different lengths of the initial odd run. The one-step valuation of the unshortened odd update is yet another readout:

| $h\bmod8$ | Initial odd run length $v_2(h+1)$ | $v_2(3h+1)$ | $v_2(B)$ |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 2 | at least 3 |
| 3 | 2 | 1 | 2 |
| 5 | 1 | at least 3 | 2 |
| 7 | at least 3 | 1 | at least 3 |

## 3. The child phases can actually be prescribed

Use the same strong literal +2 chart, now with arbitrary consecutive addresses $(2j-1,2j)$. Its lower count is
$$
 L(j)=1280j^2+68j-65+29(f(j-1)+f(j)+j+[j\text{ odd}]),
$$
using $f(2u+d)=f(u)+(1-d)(u+[u\text{ odd}])$ and $f(0)=0$. We retain the marked flip. For $j=16t+c$ with $1\le c\le5$, the residue $L(j)-58f(t)$ mod 8 depends only on $t\bmod4$ and $c$: expand the last four recurrence steps in $f(j),f(j-1)$. When $t$ increases by four, the successive upper quotients in those steps increase by $32,16,8,4$. The first three increments vanish mod 8, and the highest bit in both suffixes is zero, so the two final increments total eight. The parity indicators are unchanged. The remaining polynomial in $j$ is unchanged mod 8. Representatives for the four desired *corrected* residues are:

| $t\bmod4$ | 1 | 3 | 5 | 7 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 3 | 2 | 1 | 4 |
| 1 | 3 | 5 | 1 | 2 |
| 2 | 1 | 5 | 3 | 2 |
| 3 | 1 | 2 | 3 | 5 |

Thus the prefix contribution is subtracted, not assumed to vanish. For integer $N\ge10^9$ and any desired odd residue of $L$, let $j_0$ be the least positive $j$ with $1280j^2-65>N$ and take $t=\lceil(j_0-1)/16\rceil$. Choose $c$ from the table after subtracting $58f(t)$. Then $j_0\le j\le j_0+19$; in particular $j\le z+20$ for $z=\sqrt{(N+65)/1280}$. The previously proved $0\le f(u)+[u\text{ odd}]\le u$ gives
$$
 N<L<L+2<N+1600\sqrt N.
$$
Indeed the upper excess is at most $1280((z+20)^2-z^2)+184(z+20)+2=51384z+515682$, less than $1600\sqrt N$ in the stated range. Distinct choices of residue use distinct $j$, and their intervals do not overlap: the quadratic part of $L(j+1)-L(j)$ exceeds $2560j$, while the original correction $29(f(2j-1)+f(2j))$ lies between 0 and $29(4j-1)$.

For cubic placement put $N=h^3$. For $h\ge10^6$ the width in §2 is greater than $1600h^{3/2}+1$, leaving room for both complete child floor intervals. Every parent therefore has **eight disjoint child intervals**, grouped into four actual +2 flips, one per possible lower phase. The first pair from the original root 1341 includes $h=2413139851$, above the threshold. At this seed the first lower phase-1 child is $14052302015029481960317362481$ and its literal sibling is two larger. Nested intervals give an uncountable family of cubic Mills constants with all floors realized as tournament counts, and any desired sequence of odd mod-8 phases can be imposed from the new seed onward. Each child's associated triangle is primitive, and there is one Berggren move between each pair of sibling triangles. These are not prime-producing constants, nor do the prescribed finite Collatz phases establish anything about Collatz convergence or an arbitrary exact Chan–Pak target.

Run **node replay.js** for the suffix selector, the carry clock and the first four sibling pairs.
