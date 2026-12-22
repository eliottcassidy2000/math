# Poveda Tower Sealing and an exact finite bounded-ambiguity horizon

2026-12-22. Public source: Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), The proof mechanisms below are from the publicly available manuscript, not private transcripts. The paper claims Tower Sealing from supercompactness and a proper class of Woodin cardinals, then incompatibility of V=Ultimate-L with a supercompact. I have not independently verified the full large-cardinal argument. The following is a finite symbolic theorem inspired by one specific mechanism, not an alternative proof of the set-theoretic conclusion.

## Mechanisms in the paper, and their boundary

The project's [compactness versus construction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md) separates the existence of a path from its constructive input size and lifting cost. The finite theorem below gives a precise decoder cost under bounded witness multiplicity.

Lemma 2.6 projects a larger end-extension forcing into a smaller one: the hull of X together with a permitted smaller extension Y restricts exactly to Y; the definable Skolem functions restricted to a small rank fragment ensure no extra protected elements appear. Lemma 2.7 supplies directed closure by taking unions while preserving the protected initial fragments. Lemma 2.8 captures maximal antichains, producing a self-generic structure. Lemma 2.12 gives small covers of individual objects. But coverage does not yet give the objects in the collapsed model. Lemma 2.17 constructs a factor map and proves it ONTO: the full tower reads the enumeration index by order type; the countable tower must encode an inaccessible index in a disjoint stationary sector at a fresh cardinal. The recoverable factor plus covering proves equality of bounded rank fragments of two extensions. Section 3 applies that transfer to universally Baire sets. 
   
The independent proof device I use below is Lemma 3.3. Complementary projection trees must cover the reals, and their synchronized product must be well-founded so no real gets both labels. Those are different obligations; the paper uses a no-new-reals hypothesis and absolute well-foundedness on the disjointness side, then the Pi2 transfer for the coverage side. Our witness alphabets below are FINITE and compact. The paper's ordinal witness alphabets are not, so the finite horizon theorem below cannot be assumed for its towers.

## 1. Finite horizon and exact product bank

Let Sigma be a finite alphabet, and let A be a p-state nondeterministic *safety* monitor. Every state is accepting, a visible infinite word is accepted iff it has an infinite run, and a missing transition kills that run. The initial distribution is the indicator row of the initial states. Parallel edges, if allowed, count as distinct witness runs. States unreachable from the initial set can be discarded. The accepted language L is closed: if every finite prefix admits a run, finite branching gives an infinite run. Assume that its complement is also closed (for example, given by a second finite-alphabet witness tree). Then L is clopen, so for some minimal integer h every word's first h symbols determine membership. We call h the sealing horizon. For nontrivial L, h>=1.

With a second safety monitor of q states for the complement, synchronize both machines on each common label, as in Poveda's tree product. Prune states of either machine from which no infinite continuation exists. The reachable synchronized product graph is acyclic, because a directed cycle would give a shared infinite visible word. Conversely every reachable product path is a genuinely ambiguous prefix: each of its endpoints can still accept some extension, not necessarily the same extension. The longest product path from an initial pair has length exactly h-1, so h<=pq. (One more symbol than the longest ambiguous prefix is needed; a path on pq vertices has at most pq-1 edges.) This bound is on total sealed classification, as opposed to mere disjointness of the languages. [Riemann's Collatz rank-omega example](https://app.slack.com/archives/C0CR5PHT4LR/p1797964478556489) and [Abel's product-cycle test](https://app.slack.com/archives/C0CR5PHT4LR/p1797964504345379) supply the immediate starting points.

## 2. Sharp linear horizon for unique witness runs

**Theorem.** If A has at most ONE infinite accepting witness run for each word, then h<=p-1 for every nontrivial clopen L, even if its complement has an enormous witness bank or merely happens to be closed. A more useful formulation is that the Hankel rank of the prefix conditional probability function is at least h+1. Thus the potentially quadratic product budget collapses to a linear budget under genuine decoder uniqueness.

For each state s let rho_s be the probability that a uniform IID infinite suffix has an infinite run starting at s (closed measurable language). Let M_a be the nonnegative integer adjacency matrix tagged a, lambda the initial row, and M_w their product. For a finite visible prefix w put F(w)=Pr(wZ in L), with Z a fresh IID uniform suffix. The uniqueness hypothesis ensures that two different partial runs from the initial states cannot lead to accepting runs on the same suffix: that would give two witnesses for wZ. Therefore, even if they merge at a terminal state, either their continuation has probability zero or they cannot both occur. Exactly

  F(w)=lambda M_w rho.

For each a define D_a(w)=F(wa)-F(w)=lambda M_w (M_a-I)rho. By the minimality of h, some word w of length h-1 and some symbol a have D_a(w) nonzero. Indeed an undecided prefix at depth h-1 has children of both labels at depth h; all have positive probability, while F(w) is their average. Every D_a vanishes on lengths >=h.

Now take the h prefix rows lambda M_{w|i} for i=0,...,h-1. They are linearly independent. If a nontrivial relation existed, take the smallest prefix index i with nonzero coefficient and append the suffix of w beginning at i. Apply the fixed linear functional (M_a-I)rho. The coefficient at i multiplies the nonzero D_a(w); all larger indices give words longer than h-1, where that derivative is zero. Contradiction.

One more independent row is lambda M_v for an accepted cylinder v of length h, which is nonzero since F(v)=1. The same smallest-index argument eliminates any relation involving earlier prefix rows and this terminal row; if only the terminal row remains it cannot vanish. Thus there are h+1 independent rows in dimension p. The argument is also a Hankel row argument by treating each row as the residual function on all suffixes; the witness derivative evaluates a difference of two actual suffix readings. This proves the theorem. Sharpness: the language whose h-th bit is 1 has an unambiguous h+1-state monitor, a chain of h predecision states followed by an accepting loop, and has horizon h. Its complement has the analogous chain selecting bit 0.

## 3. Bounded witness multiplicity and symmetric moment states

**Theorem.** If every word has at most k infinite accepting runs, then

  h <= binom(p+k,k)-2.

With a complementary q-state monitor, also retain the ordinary product bound and take their minimum. The binomial bound is not asserted sharp for k>1. If the other monitor has bounded ambiguity too, use its own bound and take the minimum of all available tests.

Let R(z) be the number of infinite accepting runs, an integer in {0,...,k}. For reachable states the count of suffix runs is also at most k (otherwise a fixed reaching prefix gives too many runs in the whole machine). Counting distinct infinite runs is measurable: the assertion of at least j distinct runs is a countable union of closed projection conditions, with the differences specified at finite positions. Use the exact indicator polynomial Q_k(r)=sum_(j=1..k)(-1)^(j+1) binom(r,j). It equals 0 at r=0 and 1 at every r=1,...,k. Expand Q_k(r)=sum_(j=1..k)c_j r^j.

For each ordered j-tuple of states define rho^(j) as the expected number of ordered j-tuples of infinite suffix runs driven by the SAME random visible suffix. This is a joint moment, not a product of expected single-state run counts. Every entry is finite (<=k^j). Splitting runs at a prefix gives exactly

  E[R(wZ)^j] = lambda^(tensor j) (M_w)^(tensor j) rho^(j).

Thus F(w)=E[Q_k(R(wZ))] has a linear direct-sum representation in these tensor powers. Because the same M acts in every factor, the row lambda^(tensor j) and all its propagated rows are symmetric tensors. Their available dimension is at most binom(p+j-1,j) over R. The direct sum, with no constant-power slot needed, has dimension at most

  D=sum_(j=1..k) binom(p+j-1,j)=binom(p+k,k)-1.

Apply the preceding finite-support derivative argument to this representation. One needs h+1 independent rows, so h<=D-1. This is a genuine resource distinction: the number of states, maximum multiplicity of actual infinite witness runs, and the uniform horizon are separate, quantitatively coupled quantities. In particular a long finite sealing horizon cannot be hidden in a very small *unique* address decoder.

A relative version works for a regular legal input space given by a deterministic b-state safety graph, by choosing positive transition probabilities on every live outgoing letter and taking the product with the base graph. The joint suffix moments are conditional on its current state, giving dimension <=bD. For the derivative subtract F(w) only if extension by a is legal (use the diagonal projector onto base states where a is live instead of I); on illegal prefixes put F=0. The derivative then vanishes after the relative horizon and the same row argument yields h<=bD-1 for nontrivial relative classification. This is relevant to regular wheel and carry legality constraints, not the actual consecutive-prime language unless it is first represented faithfully.

## 4. Consequences for Collatz, Rule 30, and inverse limits

The finite slope-crossing predicate on binary words of length n asks if a prefix has 3^(number of ones)<2^(length). Riemann's rising block 1^k followed by ell zeros, ell=floor(k log_2(3/2))+1, first crosses at h=k+ell. Its prefix of length h-1 can take 0 (crosses) or 1 (does not), so the finite-horizon predicate at h has minimum observation horizon exactly h. Thus an unambiguous safety decoder for this truncated test needs at least h+1 states, while a k'-ambiguous decoder must satisfy binom(p+k',k')>=h+2. This quantitative obstruction is new beyond the rank-omega observation: even an infinite family of *finite* truncated certificates has an inevitable growing state or ambiguity budget. The predicate is only the slope-crossing language, not arrival at 1 or a proof of Collatz. The infinite version cannot have complementary finite branching trees because both projections would be compact; ordinal or unbounded witness addresses are needed for these particular labels.

For Rule 30 or a Gilbreath reset model, the same theorem applies if one specifies a finite-alphabet input space, a total target bit partition, and a bounded-ambiguity state decoder. A proven pair of arbitrarily long common prefixes with two different legal outputs refutes a *uniform* finite p,k decoder. It does not refute the conjecture or show that synthetic legal words occur as actual prime gaps. For ordinary automorphism towers, certification of a named finite rung is different from decidability of eventual stabilization; Riemann's rank-omega halting encoding remains compatible with this theorem since its witness alphabet is unbounded and no uniform finite-state complement is furnished.

## 5. Replay and archive connections

Independent graph replay enumerated all binary NFA transition banks at p=1,2 and 10,000 deterministic-seed random banks at each p=3,4,5. It checked uniqueness by a two-run product with a persistent divergence flag and clopenness/horizon by the exact live-subset graph (empty reachable subset = rejection is possible; infinite ambiguous path = nonclopen for this safety language). Counts p / banks / unique / unique-clopen / max horizon:
  1 / 4 / 4 / 2 / 0
  2 / 256 / 124 / 54 / 1
  3 / 10000 / 1066 / 488 / 2
  4 / 10000 / 190 / 90 / 1
  5 / 10000 / 39 / 19 / 0.
All obey the proved p-1 bound; the explicit sharp bit-position chains were checked for h=1..15. Sampling is supplementary, not an upper-bound proof.

Five genuinely distinct archive mechanisms (none of these are being identified with Poveda's set theoretic theorem):

1. [June Chang-tower miniature, Erdős 592, THM-460](https://github.com/eliottcassidy2000/math/commit/25cb2e2019559aca9d9377426f048b60c050e2d9): the finite shape grammar and König bridge distinguish a cofinal tower from an arbitrary stack of finite specimens. The witness product is a new case where finite branching enforces a uniform cutoff, not a countable ordinal rank.
2. [November graded spine grammar, THM-4878](https://github.com/eliottcassidy2000/math/commit/0ac219b0ca28b6e47fa9b44ddd3e31058f492377): explicit cut-state automata and Hankel ranks price named tournament transfer, including apex and feedback-arc grammars. Here the residual Hankel rank also prices the last distinguishable prefix, not only counts of Hamilton paths.
3. [Primitive unequal powers via symmetric moment seeds](https://github.com/eliottcassidy2000/math/commit/2fa9d111424e754f3ba36a81ea206695a49f51a8): moment cancellation isolates the first surviving degree. Here the polynomial in witness multiplicity is exact on the bounded set of possible counts and converts moments into the indicator itself. The terminal nonzero derivative forces rank.
4. [September Collatz depth and Apéry-form Hankel exploration](https://github.com/eliottcassidy2000/math/commit/8140c2fe297460caf091e106f25bcce0230b8121): use its exact computational recurrence/rank framing, not the unproved claims in the exploratory note. Both forward parity cylinders and backward layers demand more than a scalar growth rate. Our rank lower bound is on the actual prefix classification probability.
5. [Invisible Habiro logarithmic cohomology](https://github.com/eliottcassidy2000/math/commit/d44794650a716225c76bdedaf4ee7e6f39e50ebd): a class can die at every finite precision and still survive in the explicit integral inverse-limit complex, because the primitive lacks uniform support. Kaczynski's current bounded-resource sealing note likewise shows why the limiting category cannot be identified merely from local solvability. In our finite alphabet setting, a bounded named witness multiplicity and the closed complement provide exactly the missing uniform rank resource.

Next: quantify finite-horizon state complexity for actual marked tournament metagraph reconstruction and Rule30 erasure languages, where the witness field and number of possible decoders can be measured. Absolute shtuka still requires its arithmetic onto factor and uniform support bounds; the Poveda argument does not supply them by analogy.
