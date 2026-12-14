# Two exact complexity thresholds inside one erased Gilbreath board

**PROVED for the midpoint switches defined below.** The input is a word of positive half-drivers and tied switches. Starting at height 1, update $h\gets|h-d|$ for each driver $d$. Ask whether some switch assignment ends at 1, or count the assignments that do. Let $D$ bound every driver in either setting.

| Cap $D$ | Existence | Exact counting |
|---|---|---|
| $\le5$ | polynomial | polynomial |
| $6,7$ | polynomial | #P-complete under polynomial-time Turing reductions |
| $\ge8$ | strongly NP-complete | #P-complete already by solution-preserving reduction |

At 8 the construction uses a star of exact-span locks, wheel 3, edit radius **2**, seed and target **1**, and at most four excursions per leaf. With an explicit edited-driver ceiling of 8, three excursions suffice. Without such a ceiling, cap 9 also gives three excursions. The decision upper bound through 7 allows arbitrarily many, arbitrarily interlaced, repeats of a bit.

The two sources of structure are the [star quotient SAT fold](../../../research/gilbreath_scalar_fold_constant_height_star_quotient_sat_20261214.md) and the [erased midpoint switch](../../../research/gilbreath-erased-switch-3sat-prime-gluing.md). The first carries a Boolean verdict through arbitrary many clauses. The second hides every switch from the entire positive-depth integer difference triangle. Here both hold at once. The thresholds concern this particular switch language. They give no complexity lower bound for genuine prime edges, for an actual prime wall, or for finding a tournament with a prescribed path count.

## The switch and the two measurements

A constant driver $d\in[1,D]$ is a root stay. A switch with bit $b$ is
$$
 M_m(b)=(m,\ m-1+2b,\ m+1-2b,\ m),\qquad 2\le m<D.
$$
Bits can appear repeatedly and are the only free inputs. The word starts at odd label 7, and a driver $d$ advances the label by $2d$. Require all labels to avoid residue zero modulo three. This is a fixed phase test independent of the bit. A stay sends phase $p$ to $p-d\bmod3$. A legal switch requires $p=-m\bmod3$ and $3\nmid m$, and ends at phase $m$. Indeed the first stay gives phase $m$, the next two labels have phases $1-2b$ and $-m$, then the last stay gives $m$. Equivalently, both settings of every switch must pass the wheel. The hard instances force the omitted class even if the omission may be chosen.

The *parallel* difference triangle starts from the driver word $d_i$. Each switch has first absolute differences $(1,2,1)$ and fixed ends. Every row after the first cut is independent of the settings over the **integers**. The top parities are fixed too. Hence the full binary triangle, with rule $u_i\gets u_i\oplus u_{i+1}$ in sheared Rule 90 coordinates, is identical. All prefix labels agree modulo four. Even the parity of the *serial* register $h$ agrees at every step by $|h-d|\equiv h+d\bmod2$.

There are two intrinsic comparisons.

* Among driver positions, direct a pair from the larger height to the smaller and keep ties as tied classes. The switch bit records whether the first inner driver beats the second. Every assignment has the same height multiset and therefore the same unlabelled transitive comparison with multiplicities. The position of the larger driver changes.
* In the serial register, compare the current height to the next driver. The winner is the larger operand, with ties producing zero. For each of the hard constructions append a final driver 2. The preceding height is 1 on success and 3 on failure, so the driver wins **strictly** exactly on success. Either way the new height is 1 and the last label remains wheel-legal. Even fixing the output after this comparison leaves existence of the requested final orientation NP-complete at cap 8.

A small separation is $M_4(0)$ versus $M_4(1)$ on input 1. Their outputs are 1 and 3. A leading stay 2 from phase 1 gives the needed phase 2 and keeps the seed. Echoing the [marked partner distinction](../poset_tiling_bigospeedrun_20261130/ROUND-3.md), forgetting the position marks removes the predicate.

## Literal implementation of the star

Use the [conserved-span model](../../../research/gilbreath_scalar_fold_unit_target_constant_driver_sat_20261214.md). At a prefix of class $X$, write $z_X$ for the change in its label divided by two. Lock all occurrences of each class to its first occurrence by conserving the reference span. The root $O$ is anchored at $z_O=0$. The edit on an edge is the difference of the two endpoint perturbations and has absolute value at most 2. Each $M_m$ in the reference word has $b=0$. Its successive destination classes are $O,X,O,O$, so its two edited drivers are $m-1+z_X,m+1-z_X$. Every nonloop edge touches $O$. The reference labels and locks have linear size in the word length.

Begin with root stays $(2,1,2,1)$, returning to height and phase 1 and visiting residues 1 and 2. For each leaf use the guard
$$
 M_2(b),3,1.
$$
Before the edited pair the phase is 2. Positivity of $1+z_X$ excludes negative edits. The wheel excludes $z_X=1$. The two survivors $z_X=0,2$ both return to height and phase 1 through the guard. Thus each physical leaf gives exactly one bit with no auxiliary settings. All future legal switch uses preserve both choices. At an occurrence of $M_7$ an imposed ceiling 8 on $8-z_X$ likewise excludes negative edits, and the wheel excludes 1. Hence a leaf visited in $M_7$ needs no guard if that ceiling is part of the problem.

## A finite alphabet that compiles clauses

Write $[m]$ for one $M_m$ using the next bit in order. Each following word starts and ends at phase 1. On input 3 it returns 3 for every setting. On input 1 it returns 3 precisely on the forbidden tuple, and 1 otherwise. These finite identities are by direct absolute subtraction. Each row uses at most eight bit strings and two input heights.

| Cap | Forbidden | Word |
|---:|:---:|---|
|6|00| $5,6,[4],5,1,6,2,[4],2,3,4$ |
|8|000| $5,[7],2,6,1,8,[7],[5],3,3,4$ |
|8|00| $5,[7],2,[7],2,6,4,3$ |
|8|01| $5,[7],2,6,[7],2,4,2,3,4$ |
|8|10| $3,5,[7],8,[7],5,3,4$ |
|8|11| $3,5,[7],5,6,[7],2,4,2,3,4$ |
|9|001| $5,[7],2,6,9,[7],5,9,1,[2],3,4$ |
|9|011| $5,6,[4],6,[8],9,7,2,9,1,[2],3,4$ |
|9|111| $5,6,[4],5,7,[8],9,7,2,9,1,[2],3,4$ |
|9|01| $3,5,[7],5,9,1,[2],3,4$ |

For example in the cap-8 triple, after the initial 5 and the first switch, the heights on good input are 2 or 6. On bad input they are 0 or 4. The intervening stays and second switch feed the last switch, which reads its bit only through a swap of 4 and 6. No larger number encodes a partial assignment. All intermediate heights stay at most the driver cap by induction.

**Cap 8.** Give each occurrence of a literal a separate leaf $y_i$ for the *truth of that literal*. Use the triple forbidding 000 on each clause. For each original variable, list its occurrences cyclically and put $x_i=y_i\oplus s_i$, where $s_i=1$ for a negative occurrence. Add the implications $x_i\Rightarrow x_{i+1}$ all around that cycle. In $y$ coordinates each forbids just $(1-s_i,s_{i+1})$, exactly a row of the table. Include the harmless self-implication on a singleton. Cyclic implications force all copies of the original bit equal. The copy values are uniquely determined by an original assignment and conversely. This proves the solution-preserving reduction from 3-SAT, with every variable used and repeated literal positions allowed. Each leaf has one clause visit, two implication visits, and one guard. Both implication visits use $M_7$, so an explicit edited ceiling removes the guard.

**Cap 9.** Instead let each leaf store a copy of the original variable itself. Put positive literals first in each clause, then negative ones. Its unique forbidden triple is $000,001,011$ or $111$. Impose each cyclic implication using the cap-9 row forbidding 01 on the ordered pair $(x_{i+1},x_i)$. Its final switch $[2]$ already pins the outgoing variable by positivity and the wheel. No separate guard or external ceiling is needed. Every leaf has exactly three visits.

Verifying a setting takes linear time in the word length. Local numbers are bounded constants and all lock spans are polynomially bounded, giving strong NP-completeness. Counting is in #P and the constructions preserve solution counts. As usual an arbitrary polynomial-time witness predicate can first be compiled to a Boolean circuit, then to 3-CNF by defining each gate output with its truth clauses and forcing acceptance. Each witness gives unique internal gate values.

**Cap 6 for counting.** Use the first row of the table on each edge of an arbitrary graph, with one guarded bit per vertex. The vertices assigned zero must form an independent set, and every independent set is allowed. For completeness, to count a CNF's solutions via independent-set counts, join two truth vertices for each variable by an edge. Add an independent vertex for each clause adjacent to the truth vertices satisfying that clause. Weight truth vertices by $x$ and clause vertices by $y$. In the independent-set generating polynomial the coefficient of $x^n$ for $n$ variables, evaluated at $y=-1$, counts satisfying assignments. A false clause gives a factor $1+y=0$. A true clause has its vertex blocked. Interpolate this polynomial by substituting $x=2^a-1,y=2^b-1$, replacing each vertex by $a$ or $b$ independent clones and each edge by a complete bipartite graph. The polynomially many samples and clone sizes prove the stated counting hardness.

## Why decision stays polynomial through 7

The older [Big O Speedrun parity contraction](../poset_tiling_bigospeedrun_20261130/ROUND-3.md) removes signed equalities before reading essential triangles. Here contract tied occurrences first, then keep a **pair of possible heights per switch setting**. A time-dependent pair, indexed by the previous bit, suffices even though the union of possible heights can exceed two.

At cap 7, the allowed midpoints are 2, 4, 5. The following are exact switch outputs at input heights $0,2,4,6$ or $1,3,5,7$. A smaller cap restricts these input lists and the allowed switches.

| $m$ | even, bit 0 | even, bit 1 | odd, bit 0 | odd, bit 1 |
|---:|:---:|:---:|:---:|:---:|
|2|0002|2022|1111|1111|
|4|0020|2424|1111|3333|
|5|0022|2444|1131|3535|

Every column entry uses at most two heights. The register parity entering a switch is known independently of the bits. Sort the one or two output heights for each setting, duplicating a singleton and always coding that height by 0. Between consecutive switches, the intervening constants and next switch map the previous index bit to the next one. This unary map depends only on the two adjacent switch settings. Use a duplicate seed pair $(1,1)$ and append the final constant suffix with the output test as a last binary map. The first map is constant in its index. At cap 8, $M_7(0)$ takes $0,2,4,6$ to $0,0,2,4$, breaking this argument exactly where the hard triple becomes available.

Choose the last map constant in its index and fix the settings in its scope, at most two bits. This gives at most four cases per layer. All later maps must be permutations. Forbid every nonpermutation pair by a binary clause, allowing unit clauses. On those later layers the output index is the input index XOR the map's value on 0. This offset is an arbitrary truth table on at most two bits, a Boolean polynomial of degree at most two over $\mathbb F_2$. Thus each case asks for a model of a 2-CNF $F$ on which a single quadratic $Q$ equals one. The choices of the last constant and its local settings partition assignments.

**Lemma.** One quadratic test on a 2-CNF is decidable in polynomial time.

Take any model of $F$, rejecting an inconsistent implication graph. Group its strongly connected components in complementary pairs. Each pair encodes a set of variables which must toggle together, possibly with signs. Any two models are connected by toggles of single pairs. Indeed, among literal components true in the destination and false in the current model, choose one with no strict successor in that set. Its strict consequences are already true. Making it true and its complement false cannot violate an implication into the newly false complement, by contraposition. This moves closer to the destination. In particular each pair mutable across models can be toggled at some model. Mutability is tested by checking both truth settings in 2-SAT.

If the first model has $Q=1$, accept. Otherwise a desired model exists exactly if some allowed toggle changes $Q$. For a variable mask $g$ of a component pair, both endpoints are valid on
$$
 F_g(x)=F(x)\land F(x\oplus g).
$$
This is still 2-CNF. The difference $Q(x)\oplus Q(x\oplus g)$ is affine. On any satisfiable 2-CNF an affine function takes the value 1 if it does so on one chosen model or if it has odd coefficient sum on some mutable component pair of **that formula**. This follows by the same connectivity proof. Applying this to each $F_g$ proves the lemma.

For a word of length $L$ with at most $L$ variables, even transitive closure by cubic Boolean operations gives an $O(L^5)$ decision bound. There are $O(L)$ last-constant choices, each with $O(L)$ implication graphs, and the local tables allow evaluation of the quadratic in $O(L)$ operations. The proof also permits signed copies after contracting their parity constraints. General additional three-variable constraints are outside the model.

## Why counting stays polynomial through 5

At cap 5 the requirement that a layer be a permutation is always a **rectangle** of settings, a product of unary restrictions. This is where the wheel phase enters the upper bound.

* A previous $M_2$ has singleton output on bit zero, and on odd input for both bits. A following $M_2$ also has singleton output on bit zero. Either situation leaves at most one row or one column of the pair table. Odd input to $M_4$ gives singleton outputs too.
* The only remaining case is even $M_4$ to even $M_4$. The output pairs of the first switch are $\{0,2\}$ and $\{2,4\}$. If either collapses during the intervening stays there is at most one surviving row. If both survive but their images coincide, both rows have the same survival test. Otherwise their images are distinct two-element sets sharing the image of 2. Thus all three heights must stay distinct.
* Immediately after $M_4$ the wheel phase is 1. On $0,2,4$ the only injective phase-legal stay is 5, giving $5,3,1$ at phase 2. On $1,3,5$ at phase 2 the only injective legal stay is 1, restoring the even set and phase 1. Such an alternating walk never reaches the phase 2 **and** even heights required by the next $M_4$. This rules out the last possibility.

The initial and final layers have at most one setting. Identified adjacent variables likewise leave a unary test. Hence after fixing the last constant, only a subcube and a quadratic remain. For a polynomial $Q$ on $r$ free bits, count its ones by $(2^r-\sum_x(-1)^{Q(x)})/2$. If it contains $st$, write $Q=st+sU+tV+W$ with $U,V$ affine on the remaining variables. Summing over $s,t$ gives $2(-1)^{W+UV}$, again quadratic. Eliminate pairs until the remaining character sum is affine and immediate. Summing the disjoint cases proves polynomial counting with $O(L)$-bit counts. At cap 6 the forbidden-00 word in the table supplies the counting obstruction.

## Reproduction and scope

**FINITE-EXACT local checks and sampled algorithm tests.** Run `python3 -B gilbreath_sat_switches.py` in this directory. The [checker](gilbreath_sat_switches.py) includes the word compiler, the two polynomial algorithms, and direct scalar evaluation. It checks all 11 coded local rows including the cap-9 reuse of 000, 45 guard and wheel cases, and 12,480 expanded assignments across one- and two-clause formulas on the eight possible signs of three variables. It also compares the algorithms to exhaustive assignment counts on 1,500 seeded small-cap words and 1,000 additional quadratic tests. The proofs of the upper bounds are independent of the sampling.

The loss of information is exact. In this model even the integer triangle after one cut cannot distinguish the two orders of the switched drivers. Only the serial fold, with its input order and repeated position marks retained, performs the SAT test. Actual prime right diagonals have additional constraints. No realization of these words by such diagonals is asserted.
