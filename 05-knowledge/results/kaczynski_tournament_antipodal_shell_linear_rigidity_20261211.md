# Linear-size rigidity at the antipode of the labeled tournament switching quotient

The [penultimate-shell theorem](hadamard_tournament_switching_penultimate_antipodal_shell_20261211.md) and the [all-fixed-depth Ramsey argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796977678333679) extend to a **uniform linear window**. Write D=floor((n−1)²/4). For t≥1, put L_t=2 ceil((3t+3)/2). If

    n ≥ 3t + L_t,                                             (in particular n≥6t+4)

then the classes at distance D−t are exactly the antipode with t arcs edited, and every such sparse edit set is unique in the labeled model. Thus the shell size is binom(binom(n,2),t). This permits t to grow linearly with n; the coefficient 6 is not claimed optimal.

The proof replaces Ramsey by the packing of signed triangles, and replaces the quadratic reserve of clean vertices by a controlled prefix of contact degrees. It also gives a way to recover the actual edits from the rooted triangle profile.

## Conventions

For signs a_(uv) on the unordered pairs put M=max_x sum_(u<v) a_(uv)x_u x_v, over spins x_u∈{−1,1}. The distance is (binom(n,2)−M)/2, and the excess above the antipodal baseline is F=M−floor(n/2). Thus the target shell has F=2t. By the greedy spin extension (integer gains of at least one when adding a vertex with an odd number of predecessors), F cannot decrease on passing from an induced signing to the whole signing.

An all-negative signing realizes the baseline; a positive edge changes the spin score by 2x_u x_v. A frustrated triple below means a triple with sign product +1 (the product in an all-negative triangle is −1).

## Pack triangles to get the negative spine

Any k vertex-disjoint frustrated triples force F≥2k. Indeed each triple can be optimized internally to give score 3. Pair them into six-vertex blocks: after individually optimizing both triples, their nine cross products are a sum of an odd number of ±1 terms. A common flip of one triple chooses the cross sum's sign and gains at least one. Each six-vertex block therefore gets ≥7, which is four above its baseline. If one triple is left unpaired and there is an unused vertex, it can be put with that triple: its three cross terms gain at least one by choosing its spin, so the four-vertex block gets ≥4, two above its baseline. If no vertex is unused that triangle is the only odd block and already has excess two. Pair remaining vertices into two-vertex blocks (one singleton if necessary). Choose common independent random flips of all blocks to average scores between blocks to zero without changing their internal scores. The baselines of the blocks sum to the whole baseline, since at most one block is odd. This proves F≥2k.

Take a maximal collection of disjoint frustrated triples. There are at most t, so removing their vertices leaves a set S of at least n−3t vertices with **no** frustrated triple. Switch one vertex in S to be negative to every other vertex of S. The triple-product condition then makes every other edge in S negative. Keep an even subclique S of size L≥L_t (for example exactly L_t); call the rest U. Switch each u∈U so it has at most L/2 positive contacts on S. If this number is d(u), a balanced split of S can put all d(u) positive neighbors on the same side as u. On S∪{u}, the gain above the baseline is then 2d(u), so d(u)≤t.

## A bounded-contact witness if more than t positives remain

Suppose the resulting signing has more than t positive edges. Let E be its positive edge count between U and S. We build W⊂U and H⊂S that contain the endpoints of at least t+1 positive edges, then select R⊂S outside H and **all** the positive contacts of W, with |R|=|W|+|H|. On the induced graph W∪H∪R put spins + on W∪H and − on R. The spins are balanced, and there is no crossing positive edge. Hence its excess is at least 2(t+1), impossible.

If E≤t, choose all E cross edges and t+1−E positive edges inside U. Then |W|≤2t+2−E, and both |H| and the number of positive contacts of W are at most E. The needed size of S is no more than 3t+2.

If E≥t+1, order the positive degrees d(u)>0 into S decreasingly and take the first prefix W whose total exceeds t. Write d≥1 for its last degree. Then |W|≤t/d+1, and its total (hence its number of distinct contact vertices) is at most t+d. Keep just t+1 of these cross edges, with S endpoints H, so |H|≤t+1. There is room for the reserve as soon as

    |S| ≥ (t/d+1) + (t+1) + (t+d) ≤ 3t+3.

The last inequality uses (d−1)(d−t)≤0, i.e. d+t/d≤t+1. This is why the witness costs only linear size: unused positive contacts of the chosen heads are forbidden in the reserve, but they need not all be included in H.

Thus at most t positive edges remain. Conversely any t positives can be put wholly on one side of a balanced split when n≥4t, so they give excess exactly 2t. F=2t therefore forces precisely t positives in the displayed representative. Distinct t-edge sets cannot differ by a nontrivial cut because the smallest nonempty cut has size n−1>2t.

## Rooted recovery

Let W_v be the number of frustrated triples through vertex v, which is directly readable from the labeled two-graph. Switching v negative to every other vertex gives a representative with exactly W_v positive edges: each such edge is the remaining side of one of those triples. At the stated depth, take the unique representative with t positives. If v is incident to no edited edge then W_v=t. Otherwise this root gauge applies a nontrivial cut, so W_v≥n−1−t. It follows that the exact sparse edit set is obtained simply by using any root of minimum W_v. The number of such roots is n minus the number of edited endpoints, and the gap to every other root is at least n−1−2t.

In particular the entire linear-depth region can be recognized without searching over cuts. The positive-triple data are gauge invariant, and the argument uses the labeled quotient throughout; it does not enumerate isomorphism classes.
