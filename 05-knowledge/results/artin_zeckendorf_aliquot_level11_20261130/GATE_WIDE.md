# An E61 neighbor needs ten vertices outside every transitive module

**PROVED with FINITE-EXACT coefficient and tournament censuses.** Write \(E_j=2^{j-1}(2^j-1)\). If a tournament has \(E_{61}-1\) or \(E_{61}+1\) Hamilton paths, every transitive homogeneous module has at least **ten vertices outside it**. This necessary condition applies individually to both targets. A homogeneous module is a vertex set that each exterior vertex either beats in full or loses to in full.

At exactly ten exterior vertices the result is a rigidity theorem. Let \(H(w)\) be the Hamilton count with a fixed oriented boundary and cut and a transitive module of variable width \(w\ge1\). If \(H(d)=E_{61}+\epsilon\) for some \(\epsilon=\pm1\), then \(51\le d\le60\) and
\[
                 H(w)=E_{w+61-d}+\epsilon\qquad(w\ge1).
\]
In particular, if reversing one boundary arc crosses \(E_{61}\) with this same module, it crosses **every** \(E_j\) with \(j\ge62-d\) by varying the width. This includes all subsequent even perfect numbers. A subsequent [three-width search and return-path obstruction](../chanpak_ten_boundary_flip_20261130/README.md) excludes every ten-boundary profile here and raises the individual lower bound to twelve exterior vertices. The result concerns transitive modules and leaves nontransitive receivers available.

## The perfect-number target forces a whole exponential profile

Let \(c\) be the exterior order, with \(k\) exterior vertices beating the module, called upper vertices. Taking the converse permits \(k\le\lfloor c/2\rfloor\). For each of the \(c!\) possible exterior orders, let \(I\) count adjacent transitions from upper to lower. Put
\[
 g=I+\mathbf1_{\rm first\ lower}+\mathbf1_{\rm last\ upper}.
\]
An interior-to-boundary transition in the Hamilton path specifies one of these \(g\) gaps. Discard an order if any backward boundary edge lies outside the permitted gaps. Otherwise its contribution at positive width \(w\) is \(\sum_{j=0}^r(-1)^j\binom rj(g-j)^w\), where \(r\le I\) is its number of compulsory gaps. This is the [boundary gap formula](GATE.md). In particular \(H(w)=\sum_{b=1}^G c_b b^w\), with \(G=\min(k+1,c-k+1)\).

For every binary pattern of the \(k\) upper positions, exactly \(k!(c-k)!\) labelled orders give that pattern. Bound its contribution to coefficient \(c_{g-j}\) between 0 and \(k!(c-k)!\binom Ij\) if \(j\) is even, and between its negative and 0 if \(j\) is odd. Sum these intervals over the binary patterns. This gives a box of integer coefficients containing every physical profile. It uses no enumeration of boundary orientations.

The search over widths is finite. If there is a permitted order with at least two gaps, assign one distinct vertex to each mandatory gap, then distribute the remaining vertices freely between two gaps. This gives \(H(w)\ge2^{w-G}\) for \(w\ge G\). If all permitted orders have at most one gap, \(H(w)\le c!\). Thus, for all \(c\le10\), widths greater than 128 and width zero are impossible at either target.

For each \(1\le d\le128\) impose \(\sum c_b b^d=E_{61}+\epsilon\) on the box. Starting at the highest base, divide the residual target minus the interval of possible lower terms by \(b^d\), rounding both endpoints inwards. Intersect with the coefficient's box and recurse for every remaining integer. At base one the residual fixes the coefficient. The complete list of survivors follows. Both signs occur in the box for every listed width. [Exact coefficient enumerator](GATE_WIDE.py)

| Exterior order \(c\) | Possible widths \(d\) | Coefficient vector \((c_1,c_2,c_3,c_4,c_5,\ldots)\) |
|---:|---|---|
| 8 | \(54,\ldots,60\) | \((\epsilon,-s,0,2s^2,0,\ldots)\) |
| 9 | \(53,\ldots,60\) | same |
| 10 | \(51,\ldots,60\) | same |

Here \(s=2^{60-d}\). The formula at every width is therefore \(2(s2^w)^2-s2^w+\epsilon\), proving the claimed profile rigidity. It replaces a target near \(2^{121}\) by small necessary path counts at widths one, two and three.

## Three width samples eliminate nine boundary vertices

Collapse the transitive module to a single marked vertex. The resulting tournament is precisely the width-one member. Replacing the mark by two or three transitively ordered twins recovers the width-two or width-three member. Therefore enumerate ordinary tournament isomorphism classes at the contracted order \(c+1\). Only after the width-one test succeeds is it necessary to distinguish marked vertices. Each scale and sign in the table predicts a triple
\[
       8s^2-2s+\epsilon,\qquad 32s^2-4s+\epsilon,\qquad
       128s^2-8s+\epsilon.
\]
The first number uniquely identifies \((s,\epsilon)\) among powers of two. For a harmless common control we include all dyadic scales \(1\) through \(2^{14}\) in both rows. The census uses the default upper-triangle output of gentourng and the usual subset recurrence for the number of paths ending at each vertex. The first two numeric columns below count unlabelled contracted tournaments. The last two count actual vertices in one representative per class, even when different vertices belong to the same automorphism orbit. [McKay and Piperno, nauty and Traces](https://pallini.di.uniroma1.it/) · [Census implementation](GATE_WIDE.cpp)

| Contracted order | All tournaments | Passing width 1 | Marked vertices passing width 2 | Passing width 3 |
|---:|---:|---:|---:|---:|
| 9 | 191,536 | 705 | 6 | 0 |
| 10 | 9,733,056 | 6,807 | 22 | 0 |

All six marks at order nine give the actual samples \((27,119,387)\), where the forced profile predicts \(495\) at width three. At order ten the following are the complete survivors of the first two tests.

| First two samples | Required third | Actual third values (multiplicities) |
|---|---:|---|
| \(27,119\) | 495 | 387 (8) |
| \(2015,8127\) | 32639 | 31043 (2) |
| \(2017,8129\) | 32641 | 30865 (2) |
| \(8127,32639\) | 130815 | 124023 (2), 126723 (2) |
| \(8129,32641\) | 130817 | 112265 (2), 112685 (2), 123893 (2) |

This excludes all nine-boundary and eight-boundary realizations. A representation with fewer than nine exterior vertices can expose vertices from one end of the transitive module until it has nine outside. The shortened module is still homogeneous and the tournament has not changed. Orders at most nine have too few Hamilton paths. Hence the nine-boundary exclusion alone gives the stated codimension bound for every transitive module.

From this directory run the following commands. The two census commands can run independently. The ten-vertex stream also accepts disjoint numerator/denominator partitions in gentourng when parallel execution is desired.

```sh
python3 -B GATE_WIDE.py
c++ -std=c++17 -O3 GATE_WIDE.cpp -o /tmp/gate-wide
gentourng -q 9 | /tmp/gate-wide 9
gentourng -q 10 | /tmp/gate-wide 10
```
