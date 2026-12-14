# Exact noisy edge banks for the rank-one dyadic fiber

Use the [linked dyadic top-bit experiment](https://github.com/eliottcassidy2000/math/blob/298274c12de1a7eaad861de79288d44c5e2bd400/research/tate-dyadic-linked-anchor-one-digit-loss.md). Fix a known lower layer \(B\bmod2=ww^{\mathsf T}\) of rank one, in a retained coordinate frame of rank \(g\). Let \(h\) be the Hamming weight of \(w\). A scalar probe reads one chosen off-diagonal top bit, and the bank must be fixed before these top replies arrive but may depend on \(w\). Repetitions are allowed; each separately returned bit can be corrupted or erased. For \(s\) lies and \(e\) announced erasures let \(D=2s+e+1\). The exact optimum is
\[
D(g-h)+
\begin{cases}
0 & h=1,\\
h-1 & h\ge2,\ D=1,\\
\lceil Dh/2\rceil & h\ge2,\ D\ge2 .
\end{cases}
\]
In the K5 case with all five support bits nonzero, four edge reads suffice cleanly, but the sharp bank against one lie is **eight**, not twelve (repetition of a tree) or thirty (universal repeated edge bank).

## Reduction to one cut code and independent repeated bits

The top-bit code is \(\{(Xw)w^{\mathsf T}+w(Xw)^{\mathsf T}: X\in\mathbb F_{2^g}\}\). Multiplication sends the field bijectively to the vector space via \(X\mapsto Xw\) for nonzero \(w\). Therefore every vector \(y=Xw\) is possible, and adding \(w\) to \(y\) does not change the codeword. Put \(S=\operatorname{supp}w\). On \(S\) an edge reads \(y_i+y_j\), the incidence of a cut. Between \(S\) and one outside vertex \(t\), every edge reads the same \(y_t\). Edges between two outside vertices read zero. This is a direct product of the supported cut code and one independent bit per outside vertex, apart from the fixed affine offset supplied by any representative.

For unique decoding, every two distinct candidate response words must have Hamming distance at least \(D\): erase up to \(e\) disagreements and split the rest into at most \(s\) per side for the converse. The cuts on \(S\) thus require a multigraph where each nontrivial cut has at least \(D\) edges. Each outside bit requires \(D\) separate reads, on any edge to \(S\). These costs cannot be traded because the two parts vary independently.

## Sharp multigraph count

For \(h=1\) there is no cut, and for \(D=1\) a spanning tree minimizes the edge number. For \(D\ge2\) each vertex needs degree \(D\), giving the lower bound \(\lceil Dh/2\rceil\). For even \(D\) take \(D/2\) copies of a spanning cycle (two parallel edges for \(h=2\)). For odd \(D\ge3\), take \((D-1)/2\) spanning cycles and add an edge cover of \(\lceil h/2\rceil\) long chords: on the cyclic index set choose \((i,i+\lfloor h/2\rfloor)\) for \(0\le i<\lceil h/2\rceil\). Each cut that meets the base cycle at least four times already has at least \(D\) crossings. The other nontrivial cuts have a contiguous smaller shore of size at most \(\lfloor h/2\rfloor\). No long chord has both ends in such an interval and every vertex meets a chord, so one extra crossing is guaranteed. For \(h=2\) the prescription simply takes \(D\) parallel edges. This attains the degree bound. A replay checked 147,204 cut instances for \(2\le h\le13\) and \(1\le D\le9\).

If the bank instead has to be fixed **before** knowing \(w\), the optimum for all rank-one inputs is \(D\binom g2\). Any edge can be the sole difference between two candidates by taking \(w\) supported at one endpoint and \(y\) at the other. Conversely repeat every edge \(D\) times. This does not price adaptive querying *after* corrupt replies or pointwise transport marks.

Archive transfers: [noisy mixed-count pins](https://github.com/eliottcassidy2000/abstract-structures/blob/a86554af04ed20131f045e73eb45d50ff3462e89/abstract-concepts/tate-noisy-mixed-count-bank-and-pin-multicover.md) provide the distance criterion, but the competitor sets here are all graph cuts, not pairs of sibling pins; [phase-priced pair stencils](https://github.com/eliottcassidy2000/abstract-structures/blob/4a8e737b0fca38a4009e5704b6f2e6ddd86f7d98/abstract-concepts/phase-priced-pair-stencil-coarea.md) motivate separating an odd correction from an even layer; [marked shore-column compression](erdos600-common-subadditive-shore-loss-marked-strand-compression.md) motivates pooling exact equal columns, here all edges from one outside vertex into the support. None identifies the original problems with one another.
