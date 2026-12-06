# Smaller hidden unions and the order-eight Moore mirror

Two continuations of [the 55-reflection and decisive probes](OGG-TORSION-THE-55-REFLECTION-AND-DECISIVE-UNION-PROBES.md). The previous detectability census remains exact for its original all-paired model.

## 1. One singleton choice preserves the hidden-union obstruction

Use \(d\ge3\) logical choices. The first \(d-1\) each choose a member of a two-label pair. The last chooses \(\varnothing\) or the singleton \(\{e\}\). Call a word even or odd by the sum of its logical bits modulo two. Let \(M\) be the singleton 0-label of the first pair. Generate \(\mathcal A\) by the even words and \(M\), then swap the even word layer for the odd one to obtain \(\mathcal B\).

The common sets, apart from \(M\), are:
- faces with at least two doubled full pairs, either with \(e\) or without;
- every face having just one doubled full pair and \(e\) present;
- faces having only the first pair doubled and \(e\) absent, with odd parity among the other full pairs.

Indeed two doubles allow either value at each while keeping even parity. At one double and with \(e\) present, one containing even word has \(e\) and the other fills the missing label. Without \(e\) a one-double face has only one compatible even word and needs the marker to finish the first pair. In particular no odd word is already present. The two size counts agree:
\[
|\mathcal A|=|\mathcal B|=2\cdot3^{d-1}-(2d+1)2^{d-3}+1.
\]
The initial 15 shrinks to 12 because \(d=3\) now needs only five coordinates. Explicitly, with bit labels \(1,2,4,8,16\), the three lines are

    Common  1 11 15 23 27 29 30 31
    A only  5 10 22 25
    B only  6  9 21 26

Every observation of at most \(d-1\) coordinates misses some logical bit and pairs the changed even/odd slots by toggling it. This preserves all measured multiplicities. The only bad unions are \(M\) with an odd word having first bit 1 and \(e\) absent, in either order; the remaining full bits have even parity. Indeed two distinct odd words with different full choices either differ in at least two full pairs or differ also in the \(e\) bit, and the latter case produces the allowed one-double \(e\)-present face. Unions with the common faces are allowed for the same reason, apart from the stated marker failure. Thus there are \(2^{d-2}\) bad ordered pairs, two at \(d=3\): masks 1 and 6, with missing result 7. Adding \(\varnothing\) to both families gives size 13 without changing the obstruction (Mazur permits a rational point of order 12, not 13; 13 is an Ogg prime).

**Projection sharpness.** A probe missing a logical choice cannot distinguish the supports. At width \(d\) there is just one probe per full pair, plus \(e\). A projected failure must show the first marker bit; if any other single probe is positive, two doubles recover the alleged missing result. If none is positive, the projected result is already the marker. Therefore at most \(d\) retained coordinates cannot expose nonclosure. At \(d+1\) one full pair is doubled. Double the first pair and choose the remaining full probes so their opposite labels have even parity, giving \(2^{d-3}\) probes. Or double a nonfirst full pair, keep the marker, and probe one label in each remaining full pair: the doubled pair can supply the unique bit completing even parity, again giving \(2^{d-3}\) probes per doubled pair. These are the only cases: a positive nonmarker singleton can hide the failure by allowing two doubles, while observing the first 1-label instead of its marker can hide the added marker entirely. Hence exactly \((d-1)2^{d-3}\) minimal probes distinguish closure; at \(d=3\) their masks are 27 and 29. The formulas agree with exhaustive projections for \(d=3,4,5,6\). Trying two singleton logical choices already makes this parity trade fail: an odd word with both singleton bits present is the union of two even words, each omitting a different singleton. It would then already lie in \(\mathcal A\), and the replacement ceases to preserve size.

**Five is minimal for the number of coordinates.** For four coordinates, an exhaustive census of all \(2^{16}=65,536\) families (including the empty family) gave 4,960 union-closed ones and 61,419 distinct count signatures, with no signature having both kinds. The signature is total size, the four individual inclusion counts, and the six pair inclusion counts; these determine all pairwise probabilities. Fewer coordinates embed by adjoining unused labels. One elementary replay:

    seen = {}
    for family in range(1<<16):
        S = [x for x in range(16) if family>>x&1]
        sig = (len(S),) + tuple(sum(x&m == m for x in S)
                   for m in range(1,16) if m.bit_count() <= 2)
        closed = all(family>>(x|y)&1 for x in S for y in S)
        assert seen.setdefault(sig,closed) == closed

The lower bound concerns ground-set size, not global minimal family size.

## 2. The two 25s carry Hoffman–Singleton, but the mirror cannot lift at order two or four

Label the Paley-11 arcs by midpoint \(m\) and square directed difference \(d\). In the two nonzero-midpoint shores put
\[
b=\log_4 d,\qquad a=\log_4(\chi(m)m)-b\pmod5 .
\]
This is a bijection of each shore with \(\mathbb F_5^2\). On the positive shore use Robertson points \(P(a,b)\) and on the negative shore lines \(Q(m',c)\). Within rows use steps \(\pm1\) for points and \(\pm2\) for lines, and between shores use incidence \(b=am'+c\). This is the [Robertson Hoffman–Singleton graph, in Hafner's coordinates](https://link.springer.com/content/pdf/10.1023/A%3A1025136524481.pdf). Actual simultaneous multiplication by 4 on the Paley deck increments the two height coordinates and preserves all these edges. The bare Paley mirror swaps the shores at equal \((a,b)\), which does not preserve the graph.

In fact **all 1,000 graph automorphisms swapping these prescribed shores have order exactly eight**. To see the order claim, a swap must map whole rows to rows, since the within-shore components are five-cycles. Write it as
\[
P(a,b)\mapsto Q(f(a),u_a b+v_a),\quad Q(m,c)\mapsto P(g(m),w_m c+z_m).
\]
A row-cycle isomorphism in either direction has slope \(\pm2\) over \(\mathbb F_5\). Cross incidence for all \(a,m,c\) and \(b=am+c\) forces the same slope \(u_a=w_m=u\) everywhere, followed by \(z_m=g(m)f(a)+uam+v_a\). Subtracting at two distinct values of \(m\), then varying \(a\), forces \(f(a)=la+k\), \(g(m)=rm+s\), \(lr=-u\). The remaining equations are \(v_a=t-sl a\), \(z_m=rk m+sk+t\) for a constant \(t\). Conversely these equations suffice. That gives \(2\cdot4\cdot5^3=1000\) swaps. On either shore their square is affine triangular with diagonal entries \(-u,-1\), of orders four and two respectively. They are distinct and neither is one; therefore the square can first be translated to a unique fixed point and then diagonalized, and it has order exactly four. The swap has order eight. In particular \(P(a,b)\mapsto Q(a,2b)\), \(Q(m,c)\mapsto P(-2m,2c)\) works, but its fourth power sends \(a\mapsto-a\), not to \(a\). This agrees with the classical size-2000 stabilizer of the two shores; the connection here is the exact order cost of retaining the graph on the Paley labels.

The remaining five arcs \(m=0\) can literally carry the rational \(C_5\) on \(X_0(11)\): map \(d=4^j\) to \([j]P\), where \(P=(5,5)\) on \(y^2+y=x^3-x^2-10x-20\), a [standard model of \(X_0(11)\)](https://swc-math.github.io/notes/files/01Weston1.pdf). Addition gives \(2P=(16,-61)\) and \(4P=(5,-6)=-P\), so \(P\) has order five. Multiplication by 4 on labels is addition of \(P\), and \(d=1\) is the marked identity. If the marked seven cells are the origin and three antipodal pairs not including the \(d=1\) pair, their internal 21 arcs split \(9+9+3\); the other 34 split \(16+16+2\), with the identity permitted as the duplicated Fibonacci label. The involution, the fivefold multiplier, and the incidence-preserving shore swap are distinct operations.