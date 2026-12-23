# Two freely moving apices and an exact sevenfold splice

**PROVED, with a finite certificate.** There are fixed tournaments $B,C$ of the **same order 275** giving a pair of ordinary Hamilton counts in ratio seven on **every** word over four letters. The lower counts have gcd one. At every width $n\ge2$, even fixing two leading letters to force strong connectivity and uniform growth, there are $4^{n-2}$ input words of height $\asymp 3^n$. Distinct words need not give distinct heights. This removes a counting obstruction to exact coverage, leaving Chan–Pak **OPEN**.

## The attachment and its three coordinates

For $w=((u_i,v_i))_{1\le i\le n}$ take a transitive chain with all arcs forward. Add $a\to b$, letting $a$ beat $i$ iff $u_i=1$ and $b$ beat $i$ iff $v_i=1$. Both bits at every site are independent. Encode the letter by $2u_i+v_i$. Append a nonempty tournament $D$ with every chain vertex beating $D$ and all of $D$ beating $a,b$. Denote the Hamilton count by $W_D(w)$.

Write $K_j(D)$ for ordered covers by $j$ directed paths allowing empty slots, $Q_j(D)$ for nonempty slots, and $K_1=H$. A maximal run of vertices of $D$ must end immediately before an apex or at the end. Consequently at most three occur. As in the [universal shell argument](cauchy-chan-pak-universal-sevenfold-shells-through-eight.md), the response is a nonnegative integer combination of $Q_1,Q_2,Q_3$. Equivalently
$$
 W_D(w)=c_1(w)H(D)+c_2(w)K_2(D)+c_3(w)K_3(D)
$$
since $Q_2=K_2-2H$ and $Q_3=K_3-3K_2+3H$. This time the **host** $D$ carries the multiplier and the shell contains the two moving contacts.

Here is an explicit extension of the [two-apex run transfer](lagrange-chan-pak-two-apex-hankel-and-gilbreath-cut.md). For each order $\alpha,\beta$ of the apices assign each chain vertex to one of three gaps, numbered $0,1,2$, entirely before, between or entirely after the two apices. The assigned chain vertices appear in increasing order. Set $X$ to the indicator that $\alpha$ beats the last vertex of gap 0, $I$ that $\alpha$ beats the first of gap 1, $Y$ that $\beta$ beats the last of gap 1, $J$ that $\beta$ beats the first of gap 2. Empty readings are zero. Let $E,F$ indicate that gaps 1,2 have no chain sites, and $e=[\alpha\to\beta]$.

Since each $D$ run comes after the chain sites of its gap and cannot follow an apex directly, the generating polynomial of possible run placements is
$$
 (1-X+t)\big(I(1-Y)+eE+tI\big)(J+F+tJ).
$$
Indeed a run repairs the last comparison of a gap and leaves its first comparison unchanged. Multiply the coefficient of $t^j$ by $Q_j(D)$ for $1\le j\le3$ and sum over both orders and every assignment. After the basis change the contributions to $(c_1,c_2,c_3)$ are
$$
 \big(XYIJ-(X+Y)IF-eXEJ+eEF,\quad
 -(X+Y)IJ+eEJ+IF,\quad IJ\big).
$$
**Correction.** The original display subtracted an extra $eEJ$. The
coefficient of $H(D)$ is the derivative of the run polynomial at $-1$.
The empty-middle part is $eE(F-XJ)$. For the one-letter word 1 and a
singleton terminal the old reading gave four paths. Splitting at the
apices gives five. The sevenfold identity uses linearity in all three
coordinates and survives unchanged.

In particular the degrees in the two freely moving bit strings are bounded by four, three and two. For $c_3$ choosing the two first sites in gaps 1 and 2 gives
$$
 c_3(w)=\sum_{i<j} 2^{j-i}3^{n-j}(u_i v_j+v_i u_j).
$$

## The certificate

The [checker](../04-computation/experiments/chan_pak_spliced_independent_apices.py) contains signed multiplicities of blocks of order at most nine and their full outgoing adjacency masks. Form $B$ by taking the negative entries with their absolute multiplicities in list order, and $C$ from the positive ones. Orient all cross arcs from earlier to later blocks. A path in any given slot restricts to a path or the empty set in each block. Conversely the restrictions concatenate. Thus $K_j$ multiplies under this ordered join for all $j$.

**FINITE-EXACT.** Direct subset recursion counts paths on every induced subset of each listed block. Sum products on ordered bipartitions and tripartitions to get the three slot counts, including empty slots. Integer multiplication verifies
$$
 K_j(C)=7K_j(B)\quad(j=1,2,3),\qquad
 \gcd(H(B),K_2(B),K_3(B))=1,\quad
 \gcd(H(B),30\cdot7\cdot23\cdot61)=1.
$$
Run `python3 -B 04-computation/experiments/chan_pak_spliced_independent_apices.py` for the full integers and factorizations. Discovery used prime-exponent vectors in three separate rows, targeting an excess of one at seven in each row and zero elsewhere. To keep the resulting triple primitive, for each candidate prime except seven we excluded it from at least one row. At seven the lower first row was kept free of that prime. Integer lattice reduction found a short signed relation. Only the displayed witness and the integer recursion enter the proof. No minimality of 275 is claimed.

Now $W_C(w)=7W_B(w)$ at every length. The empty word, one-letter word 2, and two-letter word 21 give rows $(1,0,0),(1,1,0),(-1,4,2)$ of determinant two. Since $H(B)$ is odd, the gcd of these three heights is one. Prepending any number of zero letters adds only sources in a forward chain. Even at every fixed length at least two the unrestricted family has gcd one. A single strong example at word 33 gives the row $(-11,5,4)$ and has lower count coprime to **all three** lower slot counts. The former example 302 has corrected row $(-7,12,4)$ and shares a factor seven with the product of the three lower coordinates. This tests the fixed divisors directly.

## Growth and the remaining question

If the first letter is 3, every vertex reaches the first chain vertex via the block and the apices, and that vertex reaches all others. If the first two letters are 33, assign the first site to gap 1 and the second to gap 2, then use any of the three gaps for each remaining site. Three nonempty runs work in all these orders. Thus
$$
 2\cdot3^{n-2}Q_3(D)\le W_D(w)
 \le 2\cdot 3^n(3Q_1(D)+3Q_2(D)+Q_3(D)).
$$
This bound holds with $D=B$ or $C$. There is no exponential shortage of unrestricted four-letter addresses here. If each contact row must itself have no adjacent ones, however, the number of words becomes $O(\phi^{2n})$ with $\phi^2<3$. The same lower height bound up to a constant holds for a legal fixed prefix 21, by using the order $a,b$. Consequently that restricted prefix family is sparse. A simultaneous legal-word requirement and a free four-letter requirement are different arithmetic searches.

The open issue is whether the count values overlap enough to cover arbitrary prescribed primes. The fixed cost of the splice is large, and neither multiplicity nor sorting of integer values follows from the input count.
