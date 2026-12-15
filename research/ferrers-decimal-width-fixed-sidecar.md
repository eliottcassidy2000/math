# The optimal fixed repair for two decimal Fibonacci widths

**FINITE-EXACT on the 377 guarded twelve-slot words.** Given the units digits of both Fibonacci widths and the three oriented endpoint bits, the optimal fixed function of the carries has **six symbols**. One signed intersection modulo six attains it. With only the two units digits given, the smallest carry alphabet becomes **seven**. A cyclic linear intersection then needs modulus **nine**, and modulus **ten fails**. The obstruction is the extra factor of two in the change from a single carry to a physical half-glue reading.

## Source, observation and target

At positions $j=0,\ldots,11$ choose a word with no adjacent ones. Each occupied site contributes $(F_{j+2},F_{j+1})$ to $(n,B)$, with $F_0=0,F_1=1$, and increments count $k_{j\bmod3}$. Write $k=2q+b$ with $q=(x,y,z)$ and $b$ binary. In [the guarded splitting-line calculation](eight-plane-determinant-ferrers-guarded-carry-intersections.md) the canonical lift reads
$$
 b_i=1-T^+\cdot C_i^+,\qquad
 a_{ij}=T^+\cdot U_{ij}-1=q_i+q_j,\qquad
 a=(x+y,x+z,y+z).
$$
The widths give the relative signs already, since $(n,B)\bmod2=(b_0+b_2,b_0+b_1)\bmod2$. The [decimal precision theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/DECIMAL-RETURN.md) recovers the whole word with a further tens digit of either width. Here the extra observation is a fixed function of indicated counts or intersections, without access to the two widths. It aims to recover $q$ or the histogram $k$, as specified. The decoder can use the widths. A fixed read must work in all fibers at once.

| Public information | Extra observation | Target | Minimum |
|---|---|---|---:|
| Units digits and $b$ | Arbitrary function of $q$ | $q$ | 6 symbols |
| Units digits and $b$ | Signed combination of $a$ modulo $m$ | $q$ | $m=6$ |
| Units digits and $b$ | Selected individual bits of $a$ | $q$ | 4 bits |
| Units digits | Arbitrary function of $q$ | $q$ | 7 symbols |
| Units digits | Signed combination of $a$ modulo $m$ | $q$ | $m=9$ |
| Units digits | Selected individual bits of $a$ | $q$ | 5 bits |
| Units digits | Arbitrary function of $(q,b)$ | $k$ | 8 symbols |
| Units digits | Arbitrary function of $q$ and a single orientation bit | $k$ | 10 symbols |
| Units digits | Signed combination of $(a,b)$ modulo $m$ | $k$ | $m=12$ |

The orientation bit in the penultimate row is computed from $b$ alone. These costs concern the guarded subset of the [marked test family](eight-plane-ferrers-node-count-parity-and-line-bank-index.md). The [two adaptive intersection digits](eight-plane-ferrers-decimal-two-digits.md) address all unguarded histograms with a different observation. None of these counts asserts effectivity on the pinned surface.

## Six when orientation is public

Join distinct carry triples that share a public report. A fixed carry function works exactly when it colors this graph properly. The [modulo-sixteen observer](ferrers-width-fibers-optimal-five-symbol-fixed-sidecar.md) needed five colors even though each individual fiber needed at most two. With decimal units and $b$ there are 182 reports, up to five carry triples per report, and 32 edges on eleven vertices. For reference their order throughout is
$$
 000,\ 001,\ 002,\ 010,\ 011,\ 020,\ 100,\ 101,\ 110,\ 111,\ 200.
$$
The six vertices $000,001,010,011,100,101$ form a clique. The color
$$
          (2a_{02}+a_{12})\bmod6=(2x+y+3z)\bmod6
$$
separates every edge, giving the colors $0,3,0,1,4,2,2,5,3,0,4$. Among the $6^3$ coefficient triples on $q$, the only working ones modulo six are $\pm(2,1,3)$. This same read works for widths modulo sixteen with $b$. The only edge of that graph missing from the decimal graph is $000$ versus $200$.

The unreduced value is between zero and six. Thus a decimal last digit of this physical combination suffices as well, and one may merge the outputs zero and six. As in the earlier question a choice of individual bits has a different price. The edges $010$ versus $101$ and $011$ versus $100$ force the second bits of $a_{02},a_{12}$ respectively. The three singleton edges from $000$ force at least two lowest bits. The two low bits of both $a_{02},a_{12}$ suffice.

## Five new edges when only the relative signs are public

There are 100 public reports. Merging complementary endpoint profiles adds exactly five edges
$$
  000\text{–}002,\quad 000\text{–}020,\quad 000\text{–}111,\quad
  000\text{–}200,\quad 001\text{–}110 .
$$
In particular $111$ extends the previous clique to seven, and the seven colors $0,1,1,2,3,2,4,5,6,6,3$ in the stated order suffice. The last new edge forces the second bit of $a_{01}$. Together with the four selected bits above that also suffices. The same repairs remain valid for the relative version modulo sixteen, whose graph is a subgraph.

**Why the cyclic minimum exceeds seven.** On the eight binary triples, the graph is complete except for $110$ versus $111$. A linear form must distinguish even that pair, because their difference already occurs on the edge $000$ versus $001$. Thus its three coefficients $l,m,n$ on $q$ have eight distinct subset sums. Also none can have twice its value zero, by the three edges from zero to the doubled singletons.

This rules out moduli through seven immediately. At eight, distinct subset sums would cover every residue. Summing a primitive eighth root of unity $\zeta$ to those powers gives
$$
           (1+\zeta^l)(1+\zeta^m)(1+\zeta^n)=0.
$$
One coefficient would be four. At nine the physical combination $-a_{01}+3a_{02}+2a_{12}=2x+y+5z$ separates every edge modulo nine.

**Why going from nine to ten fails.** At ten the three coefficients on $q$ coming from any integer combination of $a$ have even sum. They cannot all be even, so two are odd. Neither odd one can be five. They must be distinct up to sign, hence up to signs they are one and three. Their signed sums exhaust all nonzero even residues $2,4,6,8$. The last coefficient necessarily gives a subset-sum collision. Thus **no** such decimal digit works.

One additional binary comparison restores a decimal solution. Take
$$
             L=5a_{01}+3a_{02}-a_{12}=2(4x+2y+z).
$$
On the eleven carries $0\le L\le16$. Keep $L\bmod10$ and $[L\ge10]$, then divide the restored integer by two. The result separates every edge. This is the distinction between being able to name a suitable linear function of the abstract carries and evaluating it from the last digit of one integral combination of intersections.

## The cost of also recovering orientation

If $k$ itself is required, make vertices $(q,b)$ and join two distinct vertices seen at the same units digits. There are 48 vertices and 172 edges. A clique of eight consists of the six $q$ values $001,010,011,100,101,111$ at $b=000$ and the two $q$ values $000,100$ at $b=111$. The checker constructs a matching eight-coloring.

Now let the fixed encoder see $q$ and just one bit $g(b)$. In each of the four complementary endpoint pairs there is an edge with **identical** $q$. Thus $g$ must distinguish each pair. Up to renaming its outputs all choices have the form
$$
 g(b)=b_0\mathbin{\oplus}f(b_0\mathbin{\oplus}b_1,b_0\mathbin{\oplus}b_2),
 \qquad f(0,0)=0 .
$$
There are eight such functions. Collapse the vertices to $(q,g(b))$ for each choice. The decoder knows the relative signs, so the new label together with the public information still identifies $k$. Each resulting graph has a clique of ten and a ten-coloring. The calculation shows why two bits already held by the decoder can still help at the encoder. Letting the fixed encoder see the relative signs lowers the price from ten to eight.

Finally consider all signed cyclic reads $h\cdot a+t\cdot b\bmod m$. For full recovery the clique rules out $m<8$. At $m=8,9,10,11$ none succeeds. At twelve one may take
$$
                    2(2a_{02}+a_{12})+b_0\pmod {12}.
$$
Its parity resolves the orientation given the relative signs. Subtract $b_0$ and divide by two to recover the six-symbol read. For the smaller task of recovering only $q$, even allowing $t\cdot b$ gives no successful read at ten.

## Exact checks

Run `python3 -B research/ferrers-decimal-width-fixed-sidecar.py` from the repository root. The [checker](ferrers-decimal-width-fixed-sidecar.py) enumerates the 377 legal words, the graph edges and all choices of literal bits. For the full histogram and each of the eight orientation conventions it finds a clique by recursive intersection of neighbor sets and verifies a coloring of the same size. For the cyclic tests it first checks each $h$ against pairs with identical $b$. On each remaining edge orient the difference $v=b-b'$ so $v_0=1$ and exclude the residue $t\cdot v=-h\cdot(a-a')$. Trying all $t$ against these forbidden sets gives the exact counts below. The first row permits equality whenever the two $q$ values agree.

| Target | $m=6$ | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $q$ | 0 | 0 | 0 | 6 | 0 | 100 | 4,672 |
| $k$ | 0 | 0 | 0 | 0 | 0 | 0 | 3,840 |
