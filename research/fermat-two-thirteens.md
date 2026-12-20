# The two thirteens move to another pair

**FINITE-EXACT.** With the weight-two marks of [the one-step Rule 90 test](fermat-marked-cycles.md), both \(F_5\) and \(F_6\) have just two cycles with odd counts. All four counts equal 13, each split as seven original marks and six translated marks in one direction and the reverse in the other. At \(F_5\) they are the pair containing the root. At \(F_6\) they are **not**. At \(F_8\) there are three odd pairs. These are complete counts of cycles that can meet a mark.

Write \(n\) for the Fermat index, \(k=2^n,\ P=2^k+1,\ J=1+2^{k/2}\). Work on the rotation classes of the actual carry words. On units the cycle quotient is
\[
 G=(\mathbb Z/P)^\times/\langle2,3\rangle.
\]
The action of 2 rotates the word, and the carry update induces tripling. On \(r=z-1\) the Collatz branch \(z\mapsto(3z+1)/4\) acts by \(3/4\), giving exactly the same quotient. This also applies to the odd part of \(3z+1\) along any finite prefix with valuation two. Fixed powers of two in the representative are immaterial.

Let \(u_j=1+2^j,\ 2\le j\le k-2\). The original marks are \([u_j]\) and the translated ones are \([Ju_j]\). All are units. Each point \(y\) of \(G\) has a partner \(Jy\), and \(J^2=2^{1+k/2}\) makes this a pairing at a composite. Let \(a_y\) count the original marks on that cycle. Each cycle in the pair has \(a_y+a_{Jy}\) marks in the combined read.

| \(n\) | Unit cycles | Original counts on the root and partner | Combined counts, once per pair | After forgetting odd-order phases, once per pair |
|---:|---:|---|---|---|
| 5 | 6 | 7, 6 | 8, 8, **13** | 29 |
| 6 | 14 | 7, 7 | 4, 6, 6, 8, 10, **13**, 14 | 61 |
| 7 | 2 | 56, 69 | **125** | 125 |
| 8 | 12 | 32, 26 | **35**, **37**, **37**, 38, 48, 58 | 112, 141 |

## The labels on the odd pair

Each entry is the spatial offset \(j\) of \(1+2^j\). The translated marks on either cycle are the \(J\)-images of the other row for that index.

| \(n\) | Cycle label | Original offsets |
|---:|---:|---|
| 5 | \(1\) | 3, 10, 11, 20, 21, 24, 30 |
| 5 | \(-1\) | 8, 9, 12, 16, 22, 25 |
| 6 | \(28154\) | 7, 8, 10, 27, 36, 40, 45 |
| 6 | \(-28154\) | 2, 11, 23, 53, 57, 60 |

Here is how to derive the counts without following a long time orbit. Use the certified decomposition \(P=pq\) from the [earlier phase checker](../04-computation/experiments/fermat_phase_corrections.py), with the smaller prime first except at \(n=6\). Let \(i_v=(v-1)/\operatorname{ord}_v(3)\). The required numbers are

| \(n\) | \(p\) | \(i_p\) | \(i_q\) | \(c=\#G\) |
|---:|---:|---:|---:|---:|
| 5 | 641 | 1 | 12 | 6 |
| 6 | 67280421310721 | 1 | 56 | 14 |
| 7 | 59649589127497217 | 1 | 16 | 2 |
| 8 | 1238926361552897 | 1 | 6 | 12 |

Indeed \(c=(p-1)(q-1)/(2k\,\operatorname{ord}_P(3))\) by the [trivial intersection at a composite](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch). The order modulo \(P\) is the lcm of the two orders. To certify each proposed local order \(t\), test the power at \(t\) and all \(t/\ell\) for primes \(\ell\mid t\).

For \(n=5,6,7\), use \(L(x)=x^{(q-1)/c}\bmod q\). For \(n=8\), use
\[
       L(x)=(-1)^{[x\text{ nonsquare mod }p]}\,x^{(q-1)/12}\pmod q .
\]
At \(n=8\) the uncorrected read sends 3 to \(-1\), so we need the other factor's sign. In all four cases \(L\) is multiplicative, \(L(2)=L(3)=1,\ L(J)=-1\). All \(c\) possible values occur already on the original marks, proving that these labels distinguish the cycles exactly. The last column of the first table raises \(L\) to the odd part of \(c\), then pairs opposite signs.

At \(F_5\), the test \(L^2\) is precisely the cubic residue test modulo 6700417. The 13 original marks in its identity fiber split into the two rows above by \(L^3\), the quadratic sign. The nonidentity fibers each have eight marks. At \(F_6\) the corresponding test has order seven. A quadratic sign alone still detects odd mass, but cannot tell which of the seven pairs has it. At \(F_8\) even \(L^6\) is unchanged under \(J\), so a sign by itself misses every pair. The [least multiplicative degree theorem](fermat-multiplicative-degree.md) explains the repair.

## A conservation law on the spatial offsets

**PROVED.** Write \(g_j=[1+2^j]\in G\) and include \(g_1=g_{k-1}=1\) temporarily. Then
\[
        g_j g_{k-j}=g_{k-2j}\quad(1\le j<k/2),\qquad
        \prod_{\substack{1\le j<k\\v_2(j)=a}}g_j=[J]
                              \quad(0\le a<n).
\]
Indeed \([1+2^{k-j}]=[1-2^j]\), and the same substitution after multiplying by \(1+2^j\) gives the first equality. Pairing \(j\) with \(k-j\) sends each valuation layer bijectively in pairs to the next. The terminal layer is \(k/2\) alone. The two omitted boundary labels are trivial because \(1+2=3\) and \(2(1+2^{k-1})=1\bmod P\).

Thus in **every** binary character toggling on \(J\), the odd offsets and every successive layer of even offsets each contain an odd number of original marks with bit one. On the paired quotient \(G/\langle J\rangle\), each layer has product one. In particular, if its image in any elementary binary quotient has just one odd-multiplicity class, that class is the identity. In a quotient of odd order this implication can fail, as the nonidentity seven-way phase at \(F_6\) shows.

The tree conservation alone permits the trivial assignment \(g_j=1\) everywhere. It cannot force the nontriviality of \([J]\).

## Reproduction and prediction record

Run `python3 -B 04-computation/experiments/fermat_two_thirteens.py`. The [checker](../04-computation/experiments/fermat_two_thirteens.py) verifies the prime and order data, the complete image on the marks, the two counts per pair and the layer law at every displayed size.

Before fetching beyond `68e8874ad5`, the predictions were a root pair, a ternary split and a surviving sign at \(F_5\), followed by a failure of quadratic signs and a higher binary repair at some larger size. All occur. The expectation that 13 would change at the next size missed its relocation at \(F_6\). The formula for the location uses the original offset alongside the residue test. A count of odd pairs alone loses that information.
