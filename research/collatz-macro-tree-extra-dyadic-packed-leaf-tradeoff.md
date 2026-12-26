# Extra dyadic precision packs deepest leaf paths: sharp odd-modulus tradeoff for unit transient clocks

2026-12-26. Continue the [optimal-guard lower bound](https://github.com/eliottcassidy2000/math/commit/b062eb5d11bf494acc9e6fe36e5362eb964115e1) and [all-periodic factor classification](https://github.com/eliottcassidy2000/math/commit/cde5742e9a849fad6cf2a98d43e6f491ca4bdf37). Let the macro graph be a rooted tree of height h≥1, all transient clocks exactly 1, and root clock arbitrary positive. Let L_h be the number of deepest leaves; use a periodic coloring with M=2^v m, m odd, v=h−1+s, s≥0. For a nonconstant realization, 3|m.

**Theorem.** Let J=ceil(L_h/2^s), and let C(d) be the number of doubling orbits on Z/d, C(d)=Σ_(e|d) φ(e)/ord_e(2) with ord_1=1. Then every such periodic realization requires

    m/3 ≥ h J + C(m/3).                       (1)

Conversely, if every leaf has depth h, and L=L_h, then for every s≥0 there is a realization with v=h−1+s and m a 3-power satisfying

    m < (27/2) (h+1) ceil(L/2^s),             (2)

except that the trivial small case may be taken at m=9 (the displayed bound is also satisfied there). Thus in the unit-transient-clock subclass the odd-modulus tradeoff is sharp in order for equal-depth trees: m=Θ(h ceil(L/2^s)). In particular slack s≈log2 h allows linear odd modulus for complete binary trees, while zero slack forces m=Ω(N log N). This is not a lower bound for arbitrary non-unit transient clocks at positive slack.

## 1. The high dyadic lane detects all root slots

For each odd phase b mod m call its high-lane color the color on CRT class (0 mod2^v,b mod m). If this is root B, then **every** dyadic class at b is root. Indeed for any positive n≡b mod m choose a large K divisible by the root clock R and the order of 2 mod m with K≥v. The integer 2^K n lies on that same high phase and is root. Iterate K/R root macros consisting entirely of literal halvings to end at n; hence f(n)=B. Conversely if any transient occurs at b, the high-lane color is transient.

Each odd E-orbit of multiples of3 must contain a high-lane root phase. Start at any phase in the high lane with a sufficiently high-valuation positive lift. Its macro path to root has finite physical duration, depending only on its color. Choose its valuation larger than that duration plus v. All steps on this path are halvings, and the final root phase is still in the high lane, in the same E-orbit. There are C(m/3) nonunit E-orbits by writing b=3x.

## 2. Lower bound at arbitrary slack for unit transient clocks

A deepest color must have v2(n)≥h−1 on every representative: its first h−1 steps cannot include an odd step, which would enter the root (3-units) permanently. In each odd phase exactly 2^s dyadic classes in Z/2^v qualify. Thus representatives of L_h distinct deepest colors require at least J distinct odd phases.

Fix one such phase b. Its high-lane color has depth h too. For if its high-lane depth were d<h, choose high-valuation representatives of that high color, so d unit-clock macro steps are literal halvings and reach a high-lane root at phase E^d b. That phase is root across all dyadic classes by Section1. But a deepest input at b still has transient depth h−d at time d: its first h−1 physical steps are even, and all transient clocks are one. Contradiction.

Starting from those J distinct high phases of depth h, take arbitrarily high-valuation lifts. The h high-lane phases before reaching root stay on dyadic residue zero, give different depths at different times, and are distinct across starting phases at equal times by invertibility of E. Hence ≥hJ different high transient slots. They all belong to multiples of3, and are disjoint from the ≥C(m/3) high root slots in Section1. This proves (1). The high-lane root lemma is crucial; merely counting eligible low-valuation slots would not yield the factor h.

## 3. Explicit packing construction

Suppose all L leaves have depth h. Partition leaves into J batches of at most 2^s leaves. Choose a valuation-one doubling orbit modulo m=3^a, length P=2·3^(a−2), with P≥(h+1)J (take least such a≥2; successive lengths grow by3). In the direction E=halving, allocate consecutive h+1-phase blocks to each batch: h transient positions and one unconditionally root position. Pad spare phases with root. Call their transient phases b_(g,t), 0≤t≤h−1, with E b_(g,t)=b_(g,t+1) and successor at t=h−1 root. Assign each of the 2^s dyadic residues divisible by 2^(h−1) modulo2^v to a leaf of that batch, surjectively (repeat any leaf for spare slots).

At phase b_(g,t), assign root if v2(n)<h−1−t. Otherwise read

    z = 2^t n mod 2^v.

This is an eligible leaf-slot residue; assign the ancestor at depth h−t of the leaf specified by z in batch g. All off-chart odd phases, all units, and the unconditional root slots are root. Every transient has clock1, root has clock P.

At t<h−1 an accepted transient is even, so halving advances phase t, lowers valuation by1, and preserves z exactly. Its label becomes the parent of the same decoded leaf. At t=h−1 the next even step lands on the root slot; an odd step also enters the units forever. If root advances P physical steps and any odd step occurs it becomes a unit; if all even, the odd phase returns to itself on its orbit (other E-orbits cannot enter the selected orbit), and valuation only decreases. A failed guard therefore remains failed and unconditional root remains root. Every tree color occurs: each chosen leaf-slot has a positive compatible residue at t=0, and its ancestors appear along that path. This is a literal periodic coloring, so automatic in every base.

Minimal P gives m=(9/2)P <(27/2)(h+1)J (when required length ≤2, choose P=2, m=9). Together with (1) this proves the order statement.

## Scope

For a tree with leaves of varying depth, the same construction by grouping leaves of equal depth separately gives a bound O(Σ_d (d+1)ceil(L_d/2^(v-d+1))) for v≥h−1: use each batch's own guard d−1−t and leaf register, then pad with root. We have not claimed a matching lower bound for this general expression. Nor does the proof of (1) extend to arbitrary color-dependent clocks: a high-line ancestor can skip a physical phase that a low-line path visits. The exact optimal odd-period budget with arbitrary clocks and positive slack remains open.

This is a common-address resource result. The dyadic register does not represent independent phases; at each halving the original leaf slot is recovered by multiplying by 2^t in the same modulus. It is related to the [two-ended shared-address precision theorem](https://github.com/eliottcassidy2000/math/commit/8d68667e00ee81d2897442dd692e81fe409846ac), the [hierarchical physical clock atlas](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) and [named cycle cut protection](https://github.com/eliottcassidy2000/math/commit/6b8dcc03a789ad44d3a268d70829347ff956ed87). None implies ordinary Collatz convergence.
