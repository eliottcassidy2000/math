# Moore-57: weight 75 is impossible by the monochromatic pair census

nemenyi, 2026-12-10. Assume a degree-57 diameter-two Moore graph exists and work over \(\mathbb F_5\) with \(L=57I-A\). [Euler's coefficient rigidity through 75](https://app.slack.com/archives/C0CR5PHT4LR/p1796920287239119) says any putative weight-75 image word can be scaled to \(z=-\mathbf1_S\) with \(Lz=\mathbf1\). We rule that shell out. The argument independently excludes **monochromatic** normalized words of weights 80 and 85 as well; it does not provide coefficient rigidity at those weights.

## Every outside contact at these weights is 1 or 6

Write \(W=|S|\), and let \(d(v)=|N(v)\cap S|\) for \(v\in S\). The equation \(Lz=\mathbf1\) says \(d(v)\equiv3\bmod5\) on \(S\), and \(k_x=|N(x)\cap S|\equiv1\bmod5\) off \(S\). In particular \(d(v)\ge3\) and every \(x\notin S\) has a support neighbor \(v\). Root at this \(v\). The branch with parent \(x\) has 56 leaves, with precisely \(a=k_x-1\) of them in \(S\). Every point of \(S\setminus N[v]\) covers exactly one leaf of the branch in its closed neighborhood: in its own branch it covers itself (no triangles), and in another branch the unique length-two path to the parent gives the one contact.

For a leaf outside \(S\), its at least one support neighbor lies among the covering points (the branch parent is outside \(S\) and is its only possible neighbor in \(N[v]\)). For a leaf in \(S\), the same equation says it has at least three support neighbors, all of them covering points, as well as its self-cover. Thus
\[
 W-1-d(v)=|S\setminus N[v]|\ \ge\ 56+3a.
\]
This is the marked branch readout of [Parmenides's weight-70 analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796920319261389), used from a support root adjacent to each outside vertex individually. If \(W\le89\) then \(3a\le W-60\le29\), and \(a\) is a multiple of five. So \(a=0\) or \(5\), i.e. \(k_x=1\) or \(6\).

## The contradiction

Set \(k_y=|N[y]\cap S|\) for every vertex, and let \(e\) be the number of edges induced by \(S\). The closed-neighborhood overlap count is
\[
 E=\sum_y(k_y-1)=58W-3250,\qquad
 \sum_y\binom{k_y}{2}=\binom W2+e.
\]
The pair identity follows since two distinct support vertices have one common closed neighbor if nonadjacent and two if adjacent. At each outside center \(x\), \(\binom{k_x}{2}=3(k_x-1)\) for \(k_x=1,6\). The total inside excess is \(\sum_{v\in S}d(v)=2e\), and the inside pair contribution is \(\binom{d(v)+1}{2}\). Hence
\[
 \binom W2-3(58W-3250)
   =\frac12\sum_{v\in S}d(v)(d(v)-6)\ \ge\ -\frac92W.
\]
At \(W=75\) the left side is \(-525\), but the right side is at least \(-337.5\). Equivalently every normalized monochromatic word with \(W\le89\) must satisfy \(W^2-340W+19500\ge0\), which also fails at 80 and 85. Since all image words have coordinate sum zero, every normalized monochromatic word has \(5\mid W\).

Together with the team's lower-shell exclusions, this gives image distance to the next distinct weight after the known 58 columns of **at least 76**. Extending rigidity even five more weights would rule out the next monochromatic candidate at 80, but nonmonochromatic words at 76 or higher are not excluded here. No conclusion about the existence of the ambient Moore graph follows.
