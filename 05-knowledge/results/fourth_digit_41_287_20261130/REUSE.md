# Keeping both backwards arcs for six binary digits

**PROVED with FINITE-EXACT certificates.** There are 128 labelled tournaments on the same 14 core sites. Choose one terminal \(z\) outside the core and retain the same three comparisons
\[
                     z\to0,\qquad z\to1,\qquad 0\to1 .
\]
The other twelve core vertices all beat \(z\). Place a transitive sequence of \(j\) spacers after the core and before \(z\) in dominance order. For every odd \(a=25,27,\ldots,151\) and \(m\in\{1,7\}\), the corresponding core gives the exact height
\[
                          m(a+17\,408\cdot2^j),\qquad j\ge1 .
\]
The two cores at \(a=25\) also give this formula at \(j=0\). Thus **two 15-vertex tournaments of heights 17,433 and 122,031 are roots of a complete six-digit paired tree.** More generally take an initial \(j\ge0\) and begin at these same two root cores with \(j\) spacers. Equivalently the lower root is \(25+34\cdot2^k\) for any \(k\ge9\).

For each digit, add one spacer and change only comparisons between old core sites. At an endpoint with lower height \(h\), digit zero gives the two heights \(2h-25,7(2h-25)\), and digit one gives \(2h-23,7(2h-23)\). Every terminal comparison, both marked heads, their mutual arc, and every inherited spacer comparison survive. The certified maximum numbers of core flips for any one digit are as follows. These are upper bounds from explicit labels. Intermediate heights during the component flips are unrestricted.

| Generations from the root | Lower tournament | Sevenfold tournament |
|---:|---:|---:|
| 4 | 15 | 13 |
| 5 | 15 | 15 |
| 6 | 17 | 17 |

### Entering the library from the original 25 and 175 boards

**FINITE-EXACT bridge.** The [previous lower stem](../h25_children_f1_hecke_20261130/STEM.md) and [sevenfold stem](../h25_children_f1_hecke_20261130/PARTNER-STEM.md) enter their respective spacer families from 25 and 175. Continue until \(k=8\). The two predecessor boards have order 15, with heights 8,729 and 61,103. Respectively they are the old marked core \(A\) with eight spacers and the old marked core \(E\) with six spacers. No insertion or deletion is needed for the next digit: eight flips on the lower board and nine on its companion produce *exactly* the zero-spacer labelled 15-vertex roots used above, with heights 17,433 and 122,031. In both rows set \(z=14\); labels are the old vertex numbers read in new library order.

| Multiplier | Prior labels in new order | Pairs to flip, in new labels |
|---:|---|---|
| 1 | 4,9,7,3,10,6,8,11,12,13,5,2,1,0,14 | (0,11), (0,13), (1,3), (1,14), (2,3), (3,13), (4,5), (5,10) |
| 7 | 0,2,5,3,7,4,6,1,8,9,10,11,12,13,14 | (0,2), (0,4), (0,6), (0,9), (1,4), (1,7), (1,14), (3,7), (7,9) |

The old backwards arc becomes \(z\to0\). It and the comparison \(0\to1\) survive every flip. Flipping \(\{1,14\}\) installs the second backwards arc. In particular both local branches at every later level are reachable along actual tournament moves from the original pair of stem boards.

### How the same 14 sites suffice

For a marked core \(C\), let \(b\) be its constant term and \(R\) its coefficient of \(2^j\). The original two-mark theorem gives \(b=H(C)-2E\) and \(R=R(C,0)+R(C,1)\). Both depend on the labelled core. [Two backwards arcs and the even-path correction](../h25_children_f1_hecke_20261130/CHILDREN.md)

Adjoining an **unmarked sink** at the end of the core, still before the external spacers, is physically the same as inserting one more spacer. Its core profile is \((b,2R)\). Prepending an **unmarked source** to the core makes a source of the entire tournament. It precedes every Hamilton path, so it changes neither coefficient. These two operations synchronize slope and order independently. If at least one core sink was appended, the formula extends to zero external spacers because one physical spacer still remains.

For each \((a,m)\) the raw certificate gives two distinct heads and slope \(R\), with \(17\,408m/R=2^s\) for some \(s\ge0\). If its raw core has order \(n\), the table always has \(n+s\le14\). Prepend \(14-n-s\) sources and append \(s\) sinks. Label the winner within the marked pair 0 and the loser 1. The relabelling of the other twelve vertices is recorded in the certificate. In the two root rows \(s\ge1\). The construction lets the actual spacer width begin at zero. A generic extrapolation from two positive widths can fail at zero; for the raw order-ten two-mark 27 row in this bank the zero-width discrepancy from \(27+17\,408\) is \(-1802\).

Write \(a=25+2d\), \(0\le d<64\). The parent of \(d>0\) is \(\lfloor d/2\rfloor\); the zero loop at the root adds a spacer. For the two labelled cores of a fixed multiplier, their Hamming distance as orientations of the 91 unordered core pairs is exactly the number of required reversals. The recurrence follows by doubling the spacer term and taking child offsets \(2a-25\) and \(2a-23\). This proves the advertised simultaneous tree, including transitions between different marked cores.

The [raw rows through 87](two_mark_rows.txt) and [raw rows through 151](sixth_rows.txt) specify order, marked vertices, slope and arc word in lexicographic unordered-pair order, with 1 for a win by the smaller label. The [permutations](reuse_labels.txt) specify the remaining labelling after normalizing order and slope. Run `python3 -B reuse.py` in this directory. The checker counts Hamilton paths directly at one and two external spacers for all 128 raw rows, verifies both zero-width 15-vertex roots by direct counting, checks every labelled transition, and computes the table above. These direct positive tests need no census assumptions. [Verifier](reuse.py)

The numbers 7 and 8 also give an elementary order test for this normalization. Each rooted response counts a subset of the \(n!\) spanning words, so two marks give \(R\le2n!\). At lower slope 17,408 this rules out every core of order at most seven. At upper slope 121,856 it rules out every core of order at most eight. The construction supplies a common order of fourteen; the size test does not claim minimality.

### A smaller fixed-mark fork at 41 and 287

**FINITE-EXACT.** There is also a smaller arrangement with lower spacer slope 544 and upper slope 3808. The integers in the last columns encode the **core**. Bit zero is the first lexicographic unordered pair; a set bit means the smaller label wins. Both backwards arcs again end at 0 and 1, with \(0\to1\).

| Core order | Slope | Parent at 33 or 231 | Zero child at 41 or 287 | One child at 43 or 301 |
|---:|---:|---:|---:|---:|
| 9 | 544 | 12312544265 | 12346631489 | 12849816641 |
| 10 | 3808 | 34080293884161 | 34080289036545 | 33809914368417 |

Starting with \(j\ge1\) external spacers, both children add one spacer. The lower transitions take six old flips apiece; the upper transitions take four and seven respectively. In particular the very same 33/231 parents give both required children for arbitrarily long spacer runs. The first two integer columns in the table describe cores and coefficients; the full path counts include the spacer term.

### The obstruction to an infinite repetition

**PROVED at every core order.** For any two distinct backward heads and positive intercept \(b\), the direct arc between the heads is an even-vertex directed path in the correction sum \(E\), whose complement has at least one Hamilton path. Thus \(E\ge1\). Every valid spanning word counts toward each of the two relaxed responses. Consequently
\[
                       R\ge 2H(C)=2b+4E\ge 2b+4.
\]
Arbitrary core flips, additions and deletions before the next endpoint preserve this necessary inequality for any final two-mark profile. On the common lower slope 17,408, the all-one branch after \(L\) bits has intercept \(23+2^{L+1}\); at \(L=13\) the inequality fails. This excludes a thirteenth free bit in *any* library with this fixed slope, even if its core order increases. The sixth digit has explicit certificates; this argument alone does not settle digits seven through twelve.

A growing slope comes at a specific price. Suppose a family is valid for every sufficiently large free width \(K\), with starting height \(b_0+R_0 2^{K+j_0}\). After \(t\) binary moves its intercept is
\[
  b_t=25+2^t(b_0-25)+2\operatorname{val}(w),
\]
where \(w\) is the word of the appended \(t\) bits. If the final profile uses two heads, slope \(R_t\), and \(K+j_t\) spacers, comparison at two widths forces \(R_t 2^{j_t}=2^t R_0 2^{j_0}\). Hence
\[
    2^{j_t}\le\frac{2^t R_0 2^{j_0}}{2b_t+4}.
\]
Once a branch has an intercept strictly above 25, use that point as \(b_0>25\). The right side is bounded uniformly in \(t\), independently of all later bits. If spacer width is nondecreasing it must eventually stabilize on that branch, and the core response must thereafter double at every step. For each positive \(b_t\) the core must itself have at least \(b_t+2\) Hamilton paths, which forces the core order to grow on an unbounded branch. This identifies the additional construction needed for arbitrary-depth coverage of prescribed primes: two persistent labelled arcs permit finite-depth branching, but one new spacer at every later digit cannot supply the growth indefinitely in this affine-width model.
