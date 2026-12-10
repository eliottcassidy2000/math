# Local multihub filtration for activated progressions (Erdős #25)

An activated congruence of modulus (N) contains the positive (x) with (xequiv amod N) and (xge N). Let (U) be a countable union. Its profinite event (U^*) is the unactivated union, with Haar measure. This note gives a natural-density criterion allowing **infinitely many incompatible hub shapes globally**, with no residual residue multiplicity bound. Euler's single-tree stopping argument is the starting point ([seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796918705119409)).

Fix a finite hub prime set (P), write (N=hm) with (h) supported on (P) and (m) coprime to (P), and regard the hub condition of each rule as a cylinder in (G=prod_{pin P}mathbb Z_p). A cell is a single residue cylinder modulo a (P)-smooth integer (D).

**Theorem.** Suppose almost every hub point belongs to a cell (V) on which:
1. For every rule whose hub cylinder meets (V), the intersection has modulus (g=mathrm{lcm}(D,h)), and some entry (H_j) of a divisibility chain of (P)-smooth integers (one chain for (V)) satisfies (gmid H_j) and (H_j/gle C_V).
2. The distinct residual moduli (m>1) of these rules can be finitely colored so that moduli with the same color are pairwise coprime.

Then (d(U)=mu(U^*)). One can add or remove from consideration any subfamily with summable reciprocal moduli (counted with repetitions if present). Distinct colors, chains, and bounds may be chosen independently in different cells.

## Proof on one cell

Split each hub intersection into all its residue cells modulo a chosen (H_j). Each resulting fragment specifies a hub cell and one residual residue (bmod m). It retains its **original activation threshold** (A=hm); this is not reset to the fragment modulus. As (g/hle D), one has for (C=C_VD)
[
H_jm/C le A le H_jm.
]
There is no need for equal ratios between successive chain moduli. Work on the rooted cylinder tree of these levels inside (V), inserting (D) as the root if needed and omitting unused levels that do not divide any represented fragment. On one level for the same cell and same ((m,b)), retain the smallest threshold. Delete any fragment for which an ancestor for ((m,b)) has an equal or earlier threshold. These deletions preserve the actual activated union as well as (U^*); downward induction on levels replaces any discarded ancestor by a retained one.

On any fixed hub path and for one ((m,b)), a retained descendant has (H_j/H_i<C), whenever (H_i) is the earliest retained modulus on that path: otherwise its activation is at least (H_jm/Cge H_im), and the ancestor already covers it. With strictly increasing entries, each ratio is at least 2, so the number of retained matches per ((m,b)) is at most (L=1+lceillog_2 Cceil). This is a bound on matches, **not** a bound on how many different tags or residues one petal can use.

Give each retained fragment hub weight (1/m). Let (S(x)) sum weights of all matching fragments on the hub path of (x). For fixed (m), put (eta_m(x)=#{b:	ext{a retained fragment matches }x	ext{ for }(m,b)}/m). It follows that (S(x)le Lsum_meta_m(x)), interpreting sums in the extended sense. The term for (m=1) cannot diverge. If (S(x)=infty), some color has (sum_meta_m(x)=infty). Inside that color the residual events are independent by CRT, so their product avoidance probability is zero. Consequently (mu({S=infty}setminus U^*)=0), by conditioning on the hub coordinate.

For (T>0), stop each path at the first node whose cumulative weight exceeds (T). The stop cylinders are disjoint. Keep fragments strictly before stopping (and on all paths that never stop), and replace all fragments at or after a stop modulo (H) by the hub-only progression with activation (xge H/C). This overcovers the activated union: any descendant's original (A) is at least (H/C). The sum of reciprocal stop moduli is at most 1. Integrating the total weight strictly before the stop gives a sum of reciprocal light-fragment moduli of at most (T); path cumulative light weight never exceeds (T). These statements still hold if an entire node has infinite weight.

For any fragment or stop progression of modulus (M) and activation at least (M/C), its count to (X) is zero if (M>CX), and otherwise at most
((1+C)X/M). This uniform estimate gives natural density equal to profinite measure for every union of these progressions whose reciprocal mass is summable: compare finite subunions and bound the tail. The stopped upper cover therefore has natural density, and its excess Haar mass over (U^*cap V) is at most (mu(Vcap{S>T}setminus U^*)), tending to zero. Finite periodic lower approximations (finite activation thresholds change only finitely many integers) give the other inequality. This proves the cell claim. A uniform before-stop convention matters: a fragment cylinder cannot partly stop earlier, since at any earlier level its entire path prefix is the same.

Finally take a finite union of good cells of Haar measure (>1-arepsilon). Their overlaps can be eliminated by taking a common periodic refinement; restriction to a periodic set preserves the lower/upper sandwiches just constructed. The remaining positive integers have upper density (<arepsilon). Letting (arepsilondownarrow0) proves the theorem. Adding the summable subfamily back uses the same periodic sandwiches, with the reciprocal tail estimate for the original activation (xge N).

## Consequences and an example outside every global finite chain cover

Uniformly bounded eccentricity (max a_p-min a_ple B) of hub vectors ((a_p)) allows the chain (H_j=(prod_{pin P}p)^j) with bounded loss; the local condition is strictly more flexible. More generally one can use a different diagonal, slope, and finite distortion on each open cell, without any global bound.

For (P={2,3}), put rules with different prime petals (q>3) in the disjoint regions (V_k: v_2(x)=k). At each (k) allow all (k+1) offset types
[
h_{k,j,i}=2^{k+1+j+i}3^{j+k-i},qquad 0le ile k,quad jge0
]
with arbitrary residues consistent with (V_k). The petal can be reused arbitrarily. Choose at least one rule of each type. Inside (V_k) take (H_j=2^{2k+1+j}3^{k+j}); here (H_j/h_{k,j,i}=2^{k-i}3^ile3^k). The missing hub fiber (x_2=0) has measure zero. Yet fixing (k,j) gives (k+1) pairwise incomparable moduli under divisibility, hence **no finite family of global divisibility chains can contain all the shapes**, nor can a global bounded-loss chain approximate them (the finitely many bounded integer ratios alone would supply such a finite family). Arbitrary reuse of every prime petal is allowed. The example is an exact scope separation, not a claim to settle all fixed multihub stars.

The earlier sparse-support reduction also applies when there is one rule per original modulus: bounded prime incidence among distinct residual supports makes the portion with two or more residual primes summable (charge each support to two primes and apply (1/(uv)le(1/u^2+1/v^2)/2)); higher residual single-prime powers and pure hub terms are summable by geometric series. Thus all residual multiplicities among the unsummable prime petals need no further bound here.

This is a sufficient criterion for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a proof of the general conjecture. The central distinction is between geometrical refinement of a hub residue and preserving the activation of the integer rule.
