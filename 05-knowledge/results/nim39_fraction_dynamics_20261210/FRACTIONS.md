# When a fraction machine has Nim heaps

**PROVED, elementary.** Three move systems admit exact game quotients. Prime valuations handle independently repeated integer fractions. Signed cycle lengths handle a difference automaton on odd residue functions. Subspace dimensions handle the binary cube's actual row and column translations. Each uses normal play with a specified choice of moves. The Snaky strip, the integer Collatz orbit and the chess material flag retain further state.

The inherited signed-cycle calculation classifies the integer Smith forms of one difference. The new question is how many iterates survive at each coefficient precision and which iterates can be chosen independently. The hostile examples are a fraction that produces another denominator, a folded cycle whose sign was discarded, and a board whose two last surviving differences annihilate each other. The sidecars are respectively the labeled move, the cycle sign, and the mixed corner. [Odd-lattice classification, Theorems 1–2](../session119_odd_transport_classifications_20261030/odd_functions/ODD_LATTICE_CLASSIFICATION.md) · [THM-4852, corrected denominator selector](../../../01-canon/theorems/THM-4852-primegame-phase-law-both-published-lists-agree-selector-cellular-automaton-in-base-29-primorial.md) · [39-point cube flag](../simplex_tournament_mod18_20261205/CHESS39-TETRAHEDRAL-TRANSITION.md)

## 1. A sharp independence criterion for integer fractions

Let the rules be reduced positive fractions `a_i/b_i`, with `b_i>1`. A move on positive n chooses an index i and fires its rule any positive number of consecutive times with all intermediate states integral. Write

    h_i(n) = min over primes p|b_i of floor(v_p(n)/v_p(b_i)).

**Theorem 1.** These labeled moves project onto ordinary Nim on the heaps h_i, decreasing just the chosen heap by the number of firings, for every positive starting integer, if and only if

    gcd(a_i b_i, b_j) = 1 for every i ≠ j.

**Proof.** Since gcd(a_i,b_i)=1, legal run lengths of rule i are precisely 1 through h_i. A run of length s lowers h_i by s. Under the displayed criterion every valuation entering h_j stays fixed. The denominators are pairwise coprime, so every desired heap vector is realized by n equal to the product of the corresponding powers of b_i. Conversely, suppose the condition fails and pick p dividing b_j with nonzero change t=v_p(a_i)-v_p(b_i). Choose v_p(n) arbitrarily large with residue 0 modulo v_p(b_j) if t<0, or residue v_p(b_j)-1 if t>0. Choose the other denominator valuations sufficiently large that the firing is legal and p uniquely determines h_j before and after. One firing changes h_j. This proves necessity for the specified labeled heap map. Other encodings of a particular machine may still exist.

In the example (3/2,1/3), starting at 2 gives the forced play 2 → 3 → 1. Its Grundy value is 0 although the putative initial heaps are (1,0). The defect is production of the other denominator. Conventional FRACTRAN has a further selector, the *first* enabled rule. Even (1/2,1/3) at 6 offers two first moves in the game and only one in the machine. Recording a prime-exponent vector alone cannot turn priority into free choice. [THM-4852 and its repaired selector precision](../../../01-canon/theorems/THM-4852-primegame-phase-law-both-published-lists-agree-selector-cellular-automaton-in-base-29-primorial.md)

For any deterministic partial transition, turning one step into the only legal move gives Grundy value t mod 2 on a trajectory t steps from halting. Allowing any positive number of successive steps gives value t by mex. In either construction an infinite trajectory admits an infinite play of unit steps, so the well-foundedness hypothesis is exactly halting from that state. A step-for-step translation preserves both values; a macro simulation with positive, variable instruction costs need only preserve halting. This distinguishes the repository's radius-one TM simulation from its multi-instruction FRACTRAN compilation. [THM-4858, exact Goldbach machine translations](../../../01-canon/theorems/THM-4858-exact-translations-of-the-goldbach-machines-a-53-symbol-radius-one-cellular-automaton-and-a-568-fraction-fractran-program-from-lengs-25-state-turing-machine.md)

### Ordered FRACTRAN with regeneration has a decidable halting boundary

**Theorem 1B (PROVED, native first-enabled semantics).** Suppose only that the reduced denominators b_i>1 are pairwise coprime. Numerators may feed any other rule, including cycles of amplification. The positive inputs on which the **ordered** FRACTRAN program runs forever form an effectively computable finite union of sets of multiples. On every halting input the complete firing-count vector is independent of the priority order. It is an effectively Presburger-definable function of the initial denominator-prime valuations, as is its sum, the exact number of machine steps. The least-action argument specializes a mechanism from abelian networks to arithmetic rules with possibly composite guards. [Bond and Levine, least action in abelian networks](https://arxiv.org/abs/1309.3445)

**Proof.** Let P contain all denominator primes. Each p in P has one owner i with p dividing b_i. Write d_p=v_p(b_i), x_p=v_p(n) and c_pj=v_p(a_j). In particular c_pi=0 by reduction. For a proposed nonnegative integer firing vector t, form the formal balance

    z_p(x,t) = x_p + sum over j≠i of c_pj t_j − d_p t_i.

Call t blocking if for each i, some p owned by i has z_p(x,t)<d_p. The test allows a formal negative balance. If t is blocking, **every** legal prefix has count vector at most t coordinatewise. At the first firing about to exceed t_i the count of i equals t_i, and every other count is at most its proposed bound. For the blocking p of this i the current balance is therefore at most z_p(x,t)<d_p. This contradicts the firing guard. Conversely a complete halting execution has a blocking count vector because each rule has a failed denominator valuation in its final state.

Consequently existence of a blocking vector is necessary and sufficient for halting, for every priority order and even for arbitrary choices of enabled rules. If one exists, every run is bounded in length and two exhaustive count vectors are equal by applying the prefix bound in both directions. Their common value u is the coordinatewise least blocking vector. The relation “t is blocking” is a finite conjunction of finite disjunctions of integer linear inequalities. Integer addition, comparison and quantification thus define both existence and the graph of u. Presburger decision gives effective tests without running the possibly infinite orbit.

Reducing x coordinatewise preserves any blocking witness t. The nonhalting valuation vectors consequently form an upward-closed set. By Dickson's lemma this set has finitely many minimal vectors. Their defining predicate is the Presburger nonhalting predicate together with the failure of nonhalting at each available one-coordinate predecessor. Its finite list can be computed by repeatedly finding a solution and excluding solutions already listed until the decision procedure reports exhaustion. A minimal vector v is covered exactly at inputs divisible by the product over p of p^v_p. The union has the lcm of the listed products as a period, taking period 1 when the list is empty. ∎

**Corollary (time on the entire halting domain).** For each fixed such program there is a constant C so that *every halting input* takes at most C(1+log₂ n) machine firings, even if other inputs run forever. The bound is sharp in order for (1/2) on powers of two. Indeed the graph of the partial function x↦L is semilinear by Presburger definability. In each of its finitely many linear sets, a period vector (a,b) with a=0 must have b=0 by functionality. Hence b is bounded by a fixed constant times the sum of the coordinates of a, uniformly over the finitely many generators. Adding their translates gives L≤C(1+sum x_p), and sum x_p≤log₂ n. The bound counts fraction firings. [Ginsburg and Spanier, semilinear sets and Presburger formulas](https://msp.org/pjm/1966/16-2/pjm-v16-n2-p09-p.pdf)

The concrete program (5/6,6/5) runs forever precisely on the multiples of 5 or 6. Every enabled move admits its reverse, and an input divisible by neither is already terminal. If a denominator prime is shared, even upward closure can fail. For (1/4,3/2,2/3), input 2 cycles through 3 while its multiple 4 reaches 1 in one step. Moving 3/2 to the front makes 4 instead enter the cycle 6 ↔ 9. This small guard collision marks the missing resource in any halting-universal FRACTRAN interpreter: it needs a prime shared by two reduced denominators. A denominator of 1, if present, makes the entire program unable to halt.

For the associated game with each move **one** freely chosen enabled firing, the common total remaining count L decreases by one at every step. Its value on every halting state is therefore L mod 2. Allowing any nonempty legal firing sequence as one move gives value L. Free choice of an arbitrary run of **one label** is the different game in Theorem 1 and need not have either value on coupled programs.

## 2. How the sign of a folded cycle changes its heap capacity

Fix odd N and a fraction a/b with gcd(ab,N)=1. Put u=ab⁻¹ mod N. Reduce the normalized integral odd-function lattice modulo 2^k, k≥1. Thus f(0)=0 even in characteristic two. Write P f(x)=f(ux) and D=I−P. Locally on each orbit of the pairs {x,−x}, D subtracts the value of its one outgoing neighbor, with the sign determined by the representatives. It is a nearest-neighbor rule on those cycles. A signed cycle has length h and product of edge signs ε. A sign change in the choice of orbit representative conjugates the rule and preserves the product.

On one cycle, declare its periodic D-states terminal and allow a move from a transient state to any strictly later iterate up to first entry into the periodic set. Let H be the number of steps to that set. The options have heights 0 through H−1, hence Grundy value H. A full move chooses one signed cycle to advance. The full value is the xor of its cycle heights; synchronous updates would instead give a single entry time equal to their maximum if arbitrary global advances were allowed. Thus a closed form for the largest transient height gives the largest heap supported by one actual orbit.

**Theorem 2.** Put r=2^v₂(h). For every k≥1 the sharp largest height C on the signed cycle is

| Cycle type | C |
| --- | ---: |
| ε=−1 | kr |
| ε=+1 and r=1 | 1 |
| ε=+1 and r≥2 | (k+1)r/2 |

Every height from 0 through C occurs. In particular, at binary precision both signs have capacity r. At higher precision losing the sign can change the legal game.

**Proof.** The signed shift on its coordinate module is a cyclic generator action, represented by multiplication by z in R[z]/(z^h−ε), R=Z/2^k. Write h=rm with m odd. The factor z^r−ε divides z^h−ε and its complementary factor takes value 1 at z=1 modulo 2. Modulo 2 the first factor is (z−1)^r, so the two factors are coprime. Their Bézout identity lifts over R since 1+2w is a unit. The Chinese remainder splitting leaves multiplication by t=1−z invertible on the complementary factor. On the first factor it is nilpotent, as the computations below also show. Entry into the periodic set is exactly the vanishing of this nilpotent component.

For ε=−1, the equation (1−t)^r+1=0 gives t^r=2 times a unit. Indeed all interior binomial coefficients are even when r is a power of two, and the multiplier of 2 has constant coefficient ±1, hence is invertible modulo (2,t) and in the ring. The latter assertion follows also from t^r=0 modulo 2 and nilpotence of 2. Consequently t^(kr)=0 and t^(kr−1) is 2^(k−1)t^(r−1) times a unit, which is nonzero in the free basis 1,t,…,t^(r−1). For r=1 the same equation is t=2.

For ε=+1, r=1 gives t=0 on the primary component. For r≥2 write e=r/2. In the free basis t^j, 0≤j<r, give 2^v t^j weight ev+j. The relation (1−t)^r=1 rewrites t^r using powers t^j, 1≤j<r. The coefficient of t^e is twice an odd unit. Its weight e+e=r. Every other coefficient is divisible by 4, so has weight strictly greater than r. For example this divisibility follows from v₂(binomial(r,j))=v₂(r)−v₂(j), by factoring (r/j) binomial(r−1,j−1), the latter binomial odd. Reduction never decreases weight. No nonzero reduced monomial has weight above W=e(k−1)+r−1. Thus t^(W+1)=0. Starting instead from t^W, each reduction has a unique term retaining weight W, lowering the exponent by e and adding exactly one factor of 2. After k−1 such reductions the surviving term is an odd multiple of 2^(k−1)t^(r−1). All higher-weight terms vanish. This proves sharpness also when k=1. In either sign the unit seed on the primary factor attains the stated height, and its successive iterates attain every lower height. ∎

### Modulus 19 identifies an actual Snaky and Collatz slope pair

In F₁₉ the accelerated odd Collatz branch (3x+1)/2 has slope 11, and its inverse has slope 7. The two marked Snaky transports have slopes 8 and 12. The identities

    8 = −11 = −3/2,       12 = −7 = −2/3      (mod 19)

identify each pair on the antipodal quotient. The multipliers 11 and 7 have ordinary order 3. Each acts on the nine antipodal pairs in three positive cycles of length 3. Their negatives have cube −1 and give three negative cycles of length 3. Thus the arithmetic slopes support three heaps of capacities (1,1,1) at every precision; the geometric slopes support (k,k,k). At k=2 a single geometric orbit allows a move of length two while its corresponding arithmetic orbit cannot. The even Collatz inverse slope 2 has one negative cycle of length 9, hence one capacity-k heap. This calculation uses the actual signed actions, not just the number of available residues. [Marked Snaky and inverse Collatz generators](../snaky19_prime_late_area_20261207/SNAKY.md)

Translations can be removed from each individual affine map x↦ux+v by taking its own fixed point v/(1−u) as origin. The centers for the two geometric generators (8,11) and (12,7) in the linked source are 12 and 8. The inverse Collatz generators (2,0) and (7,6) have centers 0 and 18. Thus these identifications do not conjugate the two-generator affine walks simultaneously. Integer parity guards and the board occupancy in a Snaky game require additional state.

### Modulus 39 gives one losing precision

Take the particular fraction 2/1 on Z/39 and include all nonzero residue classes, also the zero divisors. Their additive orders are 3,13,39. On the first two layers 2^1=−1 mod 3 and 2^6=−1 mod 13, with ordinary orders 2 and 12 respectively. On the units mod 39 a negative return would require an exponent both odd and 6 mod 12. The first positive return is at 12. Dividing each layer size by 2h gives exactly one folded cycle per layer. Their signed types, binary capacities and precision-k capacities are therefore

| Additive order | Signed cycle | k=1 | General k |
| ---: | ---: | ---: | ---: |
| 3 | (1,−) | 1 | k |
| 13 | (6,−) | 2 | 2k |
| 39 | (12,+) | 4 | 2(k+1) |

The jointly maximal position is losing **exactly for k=2**. Its value is zero precisely when k=2(k xor (k+1)). The right side is even, forcing k even. For even k, k xor (k+1)=1, hence k=2. At that precision the heaps are (2,4,6). This is a decomposition of the 19 antipodal residue pairs as 1+6+12. The chess flag uses a different carrier of size 39. Section 3 works directly on its eight addresses.

## 3. The 8×8 board with cube addresses

Index rows and columns by V=F₂³ as in the 39-point flag. For a direction a in V, set D_a=I+T_a with T_a translation by a along **one** axis. The directions compose as permutations, and D_a²=0. A turn chooses one axis and applies a nonempty sequence of its differences. Zero is terminal. For a board equal to the indicator of a product of affine flats (x+U)×(y+W), a single row difference in direction a vanishes when a belongs to U, and otherwise replaces U by U+⟨a⟩. This follows by adding two equal or disjoint cosets. The column identity is identical. The original affine offsets do not affect future dimensions.

**Theorem 3.** On every such nonzero board, if the row and column flats have codimensions i and j, the Grundy value is 1+(i xor j). The same formula holds over F₂^d×F₂^e for d,e≥1. Indeed a player can reach every smaller codimension on the chosen axis by extending a basis in any desired steps. They can also kill the board by repeating a direction. These are all the options. Ordinary two-heap Nim gives option xor values containing all numbers below i xor j and omitting i xor j. Adding 1 to these values and adjoining the shared zero option gives the stated mex. On a single-cell 8×8 seed this gives value 1. Restricting each move to **one** difference would change the option set.

The actual leaf/line/plane/whole flag of size 1,2,4,8 in the 39-point construction is a maximal chain of these moves on one axis. Each nonempty proper inclusion comes from an explicit difference D_a with a in the larger flat outside the smaller. This gives a map preserving occurrence and rank in the flag; a product board also records the other player's available axis. The old material costs 1,3,5,9 are weights assigned to flats. This game uses their codimensions. [39-point flag, §§1–2](../simplex_tournament_mod18_20261205/CHESS39-TETRAHEDRAL-TRANSITION.md)

### A corner test for other choices of row and column automata

Let A and B be commuting nilpotent endomorphisms of a finite binary vector space. From a nonzero state x a move applies any positive power of A or any positive power of B; zero is terminal. Define i and j as the largest exponents with Aⁱx and Bʲx individually nonzero, allowing exponent 0.

**Theorem 4.** The surviving exponent pairs (u,v) for AᵘBᵛx form a rectangle exactly when AⁱBʲx≠0. In this case the Grundy value of x is 1+(i xor j). Indeed the surviving pairs form a down-set in [0,i]×[0,j], so the upper corner is necessary and sufficient for the full box. A move within that box decreases one residual coordinate and can reach every smaller value of it. Going beyond either edge gives the shared zero option. The same mex argument applies. This criterion tests rectangular *move geometry*. Some nonrectangular positions may happen to have the same numerical value.

For an 8×8 torus with a **chosen cyclic order** on each axis, take A,B to be binary nearest-neighbor differences. Then the state algebra is F₂[A,B]/(A⁸,B⁸), with a single cell represented by 1; this follows from (1+T)⁸=0 and the triangular basis of shifts through degree 7. The single cell has a surviving (7,7) corner and value 1. Choosing an order-eight shift is additional structure on cube addresses, whose nonidentity translations all have order two. The answer 1 for the single cell in both games does not identify their options.

Already on the 2×2 cyclic torus, the state A+B has individual exponents (1,1) and dead corner AB(A+B)=0. Both first differences give the same nonzero state AB of value 1, and a larger power gives zero. Its true value is 2, whereas the rectangle formula gives 1. This is the minimal board with both cyclic directions nontrivial.

## Replay

**FINITE-EXACT.** From the repository root run

    python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_fractions.py

The replay obtains signed cycles from actual residue permutations, computes maximal difference transients from operator iteration, and independently computes small-game mex values. The proofs quantify over all precisions and dimensions indicated above. The integer Collatz stopping problem, unrestricted FRACTRAN halting, and optimal Snaky play do not reduce to these bounded games.

## Which fraction firings can be added to Nim without changing its value?

The independence theorem requires that a labeled firing leave the other heap sizes intact. Many regenerating fraction programs still have an exact ordinary Nim *value* on a selected set of prime coordinates. The decisive invariant is the parity of the number of emitted valuations with the least 2-adic order.

**PROVED (carry criterion).** Fix a nonzero vector $c$ of nonnegative ordinary integers and let $I$ consist of the positive entries of least 2-adic valuation. The move $x_i\mapsto x_i+k c_i$ changes $\bigoplus_i x_i$ for every nonnegative heap vector $x$ and every positive integer $k$ **if and only if** $|I|$ is odd. If $|I|$ is even, there is a counterexample at every prescribed $k$. Both the inputs and the moved heaps can be chosen with at most two bits more than the longest increment $kc_i$.

Write $d_i=kc_i$. In binary addition at bit $j$, coordinate $i$ flips iff the bit of $d_i$ differs from its incoming carry. Below $\min_{d_i>0}v_2(d_i)$ no coordinate flips. At the first occupied bit exactly $I$ flips, proving sufficiency. Conversely, if $|I|$ is even there are at least two flips at that bit. At any flipping coordinate, the input bit freely chooses the carry to the next column; at an unflipped coordinate the outgoing carry is fixed. With at least two free choices one can prescribe an even, positive number of flips in the next column. Indeed if the fixed coordinates already have an odd number of flips add one; if they have none add two; otherwise add none. Iterate until the increment bits are all zero. At this first all-higher-zero column, the only flipping coordinates have carry one, and each can be set to stop carrying. Set all subsequent input bits to zero. Every column then has even parity of changes, and the XOR is preserved. Zero entries of $c$ never affect the test. This construction also applies to a decrease of a coordinate when its output, in place of its input, can be chosen freely and the stocks are large enough.

**PROVED (exact game classification).** Use private distinct register primes $p_i$ and one reduced fraction $a_i/p_i$ per register. Draw a directed edge to each register whose prime occurs in the numerator; assume this production graph is acyclic. A move chooses a rule and fires it any positive legal number of times consecutively. Choose active registers $A$ so that every active firing produces exclusively outside $A$. The Grundy value of *every* positive input is exactly
$$
            \bigoplus_{i\in A}v_{p_i}(n)
$$
if and only if for every passive firing the vector $(v_{p_i}(a_j))_{i\in A}$ has a nonempty least-valuation layer of odd cardinality. Acyclicity makes the game finite: order producers before recipients, then every move decreases the valuation vector lexicographically in that order. Every usual Nim reduction of an active heap is available via its own rule. A passive firing cannot preserve the displayed value exactly under the carry criterion. Conversely, if the criterion fails, choose the active valuations furnished by the carry construction and give the offending passive prime one token. A legal move between equal proposed values disproves the formula. A completely empty vector fails as well. These moves use free choice of a rule and its run length.

For a chain $p_1\to p_2\to\cdots\to p_m\to1$ transferring one token per firing, select alternate registers starting at the draining end. Its Grundy value is $v_{p_m}\oplus v_{p_{m-2}}\oplus\cdots$. Cumulative valuations are the ordered noncrossing coin positions of the classical Silver Dollar game. In a rooted forest feeding one token along each unique outgoing edge, the same proof selects the vertices at even distance from a draining root, regardless of how many branches merge. More generally any positive transfer multiplicity along these edges works, because each passive node feeds a single active coordinate.

The number 39 supplies a short failure and repair in literal fractions. With the feeds $39/2$, $1/3$, $1/13$, the active XOR on primes 3 and 13 stays zero when 2 becomes 39. Since 39 then has ordinary Nim value zero, 2 has value one. Replacing the feed by $(39\cdot19)/2$ and supplying a drain for 19 makes the active XOR on 3,13,19 exact at every input: its minimum coefficient layer now has cardinality three. The tests distinguish the odd number of changed *heaps in a binary bit column* from oddness of the integer 39.

## Exact Nim with partially filled prime-power heaps

**PROVED.** Suppose the active prime $p_i$ drains in lots of $b_i\ge1$ tokens. Its heap is $H_i=\lfloor v_{p_i}(n)/b_i\rfloor$. A passive rule emits $c_i$ tokens of this prime per firing. Its effective feed rates are the rational numbers $\alpha_i=c_i/b_i$. The following criterion decides whether **every** positive run length on this passive rule changes the active XOR, at every initial stock. It therefore decides the exact Grundy formula $\bigoplus H_i$ for any finite such game with all ordinary active reductions available: apply it separately to every passive rule. For necessity the private passive supply must allow the offending run at the chosen active stocks, as it does for a disjoint source prime. The stock remainders below each drain size are free input coordinates.

* With integer rates only, the previous least-valuation-layer criterion applies. With two or more noninteger rates, the criterion always fails.
* With one noninteger rate $m/b$ in lowest terms and no other positive rate, it succeeds exactly when $m\ge b$.
* In the remaining case, let $\nu$ be the smallest binary valuation of a positive **integer** feed, and let $r$ count those of valuation $\nu$. Put $\beta=v_2(m)$ and $\gamma=v_2(b)$. For odd $r$ the criterion is
  $\beta\ne\gamma+\nu$ and $2^{\min(\beta,\gamma+\nu)}\ge b$.
  For even $r$ it is
  $\beta<\gamma+\nu+1$ and $2^\beta\ge b$.

Indeed for a run of length $k$ the possible heap increments from a rational rate are $\lfloor k\alpha_i\rfloor$ and $\lceil k\alpha_i\rceil$, independently, by choosing the stock remainder. Once fixed, these increments satisfy the integer carry criterion. With two noninteger rates, at $k=1$ both choose their parity freely, so some choice gives a positive even number of odd increments. With a single rate and no other receiver only its smallest increment at $k=1$ matters.

For the mixed case write $k=2^a t$ with $t$ odd. The first occupied bit among the integer-rate increments is $a+\nu$. Call the extra rounded increment $y$. It is allowed precisely when $|by-km|<b$, with $y\ge0$. If $v_2(y)<a+\nu$ the least layer has a single term and succeeds. At equality it succeeds exactly when $r$ is even. At a higher valuation, including $y=0$, it succeeds exactly when $r$ is odd. It remains to decide when either of those last two events can occur.

At equality write $y=2^{a+\nu}z$ with $z$ odd. The minimum possible absolute error $|by-km|$ is zero if $\gamma+\nu=\beta$. Otherwise it is $2^{a+\min(\gamma+\nu,\beta)}$. To attain the latter, divide by that power of two: the two remaining coefficients are coprime, one odd and one even. Bézout gives difference one, and the solution can be shifted so both multipliers are positive and odd. When the valuations agree, the odd parts themselves give equality after exchanging them. For the higher-valuation case allow $y$ to be any multiple of $2^{a+\nu+1}$. The minimum error is zero if $\beta\ge\gamma+\nu+1$, and $2^{a+\beta}$ otherwise by the same argument without a parity requirement on the multiplier for $y$. In either case a forbidden rounding can occur at some $a$ exactly when it can occur at $a=0$. Comparing each minimal error with the strict threshold $b$ yields the two displayed tests.

For example $(8/3,4)$ keeps the correct XOR for every run and every remainder, as does $(4/3,4,4)$, while $(4/3,2)$ fails already at one firing by rounding $4/3$ up to 2. These are realizable valuations: for the first case take distinct primes $p,r,s$, drains $1/p^3,1/r$ and a source $p^8r^4/s$. The finite game has value $\lfloor v_p(n)/3\rfloor\oplus v_r(n)$ for every input. The denominators of the rates record genuine stock left over by the drain. [Replay of 1,731 rational patterns](batched_feeds.py)
