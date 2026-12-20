# Two-layer selector gluing is sharp for every parallel-path host

Take N≥3 internally disjoint terminal paths in the [weighted mixed-depth selector model](https://github.com/eliottcassidy2000/math/blob/7894b54b5cd047242ea564ea001b9806621f867b/research/gauss-project11-theta-sharp-mixed-depth-ratio.md). At depth two, over a DVR with residue field of size F (possibly infinite), the sharp ratio of common-potential to independent cost over all labels and positive prices is

    4k/(3k+1),   k=min(N−1,F).

In particular the two-layer binary ratio stays 8/7 no matter how many parallel paths are available. Over larger fields four paths already attain 6/5. This proves the unrestricted two-layer case of the [two-stage path calculation](https://github.com/eliottcassidy2000/math/blob/91d42ad76ca99592d8a06075559ecfb00ad2515d/research/euler-selector-two-stage-parallel-path-ratio.md), not the case of arbitrary depth.

Collapse paths to their marked totals and cheapest edge prices as in the theta proof. Let W be total weight, A the heaviest parent weight at the first layer, and c the heaviest child weight at the second. If a heaviest child descends from a heaviest parent there is no gap. Otherwise let C be the parent weight of a heaviest child chosen outside that parent, and m the largest child weight of the heaviest parent. The separate loss is D=2W−A−c. Either of these two branches is available to the common solution, so the premium is at most min(A−C,c−m). The parents are disjoint, thus W≥A+C and C≥c; hence D≥A+c, and the premium is at most min(A−c,c−m). Also m≥A/k, since the heaviest parent uses at most F children and at most N−1 paths. In the positive-gap case normalize by A to get

    premium/D ≤ min(1−x,x−1/k)/(1+x),    x=c/A.

The first fraction decreases and the second increases; their crossing is x=(1+1/k)/2, yielding the claimed bound. Equality uses k equal-weight child paths at one parent, each weight 2, and a lone outside path of weight k+1. Choose distinct child residues after the first split; if N exceeds k+1, duplicate path labels and split their weights into strictly positive pieces without changing any mass. Each configuration is realizable on a simple host by paths of length two.

A general-depth bound of 2 does not require a two-stage trie. Follow the unique cluster with more than half of total weight W as long as one exists; these choices are nested, since a child cannot weigh more than its parent. After the last majority layer extend that branch arbitrarily. In majority layers the common branch reaches the independent optimum. On each later layer the independent loss is at least W/2, whereas any common loss is at most W. Summing gives a universal factor 2 for these parallel-path hosts. The sharp general-depth constant is not determined here. These are finite selector statements, not integral descent or an absolute shtuka construction.
