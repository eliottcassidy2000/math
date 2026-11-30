# Exactly which first blue gates can an integer Collatz path traverse?

**PROVED with finite small-prime controls.** Fix an odd table modulus $q\ge3$, the native gate size $n=(q+3)/2$ and vertex labels $0,\ldots,n-1$. Fix either sign $\epsilon=+1$ or $-1$ for the **whole** walk. There is a positive odd integer whose next $n$ odd iterates, starting with itself, reduce modulo $q$ to a directed Hamilton path of $Z_n$ if and only if
$$
              q\text{ is prime and }\operatorname{ord}_q(2)=q-1 .
$$
Here an odd step is $x\mapsto(3x+\epsilon)/2^{v_2(3x+\epsilon)}$. One may choose the positive starting integer. The criterion is the same for both signs; the paths they select are different. It concerns visiting the half-table gate labels in the required order. It gives no convergence assertion.

## From individual steps to one trajectory

For labels $u,v$ an edge is usable if some $k\ge1$ gives $2^k v=3u+\epsilon\pmod q$. The eighth-wedge table supplies the products; the intercept and the sequence of exponents are essential. Given an entire path of such edges, independently select a working $k$ for each. The chosen valuation word determines one odd class modulo $2^{1+\sum k}$; CRT with the desired initial residue modulo $q$ gives infinitely many positive starts following the whole path at those **exact** valuations. Taking them sufficiently large makes every intermediate value positive. See the backwards construction in the [finite word inverse](EDGES.md).

For example, at modulus 11 the ordinary plus map has the following actual odd iterates:
$$
53,682,624,853\to157,273,315\to235,909,973\to1,382,285
\to518,357\to12,149\to1,139 .
$$
They give $0,1,2,3,4,5,6\pmod{11}$, with exponents $10,1,9,3,7,5$. At modulus 5 the plus walk $91\to137\to103\to155$ gives $1,2,3,0$.

## The compositeness obstruction

For $3\mid q$, every target of an odd edge is nonzero modulo 3. At $q\ge9$ the gate includes 0 and 3, so at least one of them would need a predecessor. For $q$ coprime to 3 put $M=n-1=(q+1)/2$. The unique residue with an edge into 0 is the solution of $3t+\epsilon=0$. For $q>5$ exactly one sign gives $t=(q-\epsilon)/3$ inside the board, and the other gives $(2q-\epsilon)/3>M$.

For the outside sign, a compatible path has to start at zero, which forces the unique increasing path. For the inside sign it must use $t\to0$: starting at zero forces the increasing path, and this would give the wrong successor at $t<M$. In the gate's interval decomposition the final two blocks have the form $[j,t],[0,j-1]$. At most one of the consecutive ascents from 0 through $t$ is missing. [Gate path grammar](../metagraph_gate_journey_exponential_shell_20261130/README.md)

If $q$ is composite and coprime to 6, take its smallest prime factor $p\ge5$. Both $M$ and $t$ for the inside sign are at least $p$, since $q\ge p^2$. In each run of $p$ possible ascents $x\to x+1$, two residue classes are impossible. At $x=-1\pmod p$ the target vanishes while the numerator does not. At $3x+\epsilon=0\pmod p$ the numerator vanishes while the target does not. This rules out both the required increasing path and the inside-sign path that could omit only one ascent.

## The multiplicative-order obstruction at a prime

Let $p=q>5$ be prime. For the outside sign the $M=(p+1)/2$ necessary ascents have distinct nonzero ratios $(3x+\epsilon)/(x+1)=3+(\epsilon-3)/(x+1)$. A proper subgroup of the multiplicative group has at most $(p-1)/2$ elements, so the powers of two must exhaust it. Conversely full order permits every one of these ascents.

For the inside sign there are fewer forced ascents. The decisive operation pairs their ratios, with fixed product 9. Since $t$ is even, allowing one exceptional ratio forces **no** exceptions on $1,\ldots,t$ once $t\ge4$. Applying the ratios at $y$ and $2y$ propagates membership of $y$ in the powers-of-two subgroup to $3y-2,3y-1,3y$ in the appropriate range. The resulting interval generates the whole group. The elementary proof for $p\ge79$ and the exact small-prime table are in the [order certificate](ORDER.md). For example, at 7 the plus sign fails on the two final adjacent ascents and at 17 the minus sign has the same obstruction. Full order suffices: every step between nonzero target and nonvanishing numerator is then possible, and the step $t\to0$ is automatic. At 3 and 5 the direct path counts in the table below settle both signs. Together these cases prove the criterion.

The set of successful moduli is thus **exactly** the set of base-two primitive-root primes. A prime-count theorem for that set transfers immediately. For example, the October 2026 OpenAI preprint states a dyadic lower bound $c_2 X/(\log X)^2$ on taking base 2; subject to that external result the same lower bound counts traversable gates with modulus in $(X,2X)$. The finite-modulus equivalence above is independent of the preprint. [Primary statement](https://raw.githubusercontent.com/openai/math/main/preprints/Primitive-roots-for-every-admissible-integer-base-October-4-2026/build/sections/00-abstract.tex)

## How many paths, and which blue line?

For an admissible prime $p>5$ the outside sign gives the ascending path alone. For the inside sign put $h=n-t-1$, let $A_h$ be the number of compositions of $h$ without consecutive singleton parts, and let $B_h$ count those whose last part is at least two. The number of distinct compatible **residue paths** is exactly
$$
                         (t-1)A_h+B_h .
$$
Indeed the final blocks are $[j,t],[0,j-1]$. At $1\le j<t$ the first of them is nonsingleton and all upper compositions are allowed. At $j=t$ the upper composition must finish with a nonsingleton. All the candidate arcs are executable by full multiplicative order. Each of the counted residue paths has infinitely many positive integer lifts.

For both signs **exactly one** of the allowed paths gives a blue incidence at $Z_n$. For the outside sign this returns to the transitive class. For the inside sign it continues to a class at blue distance two, selected by the palindromic composition
$$
                              (h,\ t+1-h,\ h).
$$
In fact a compatible path whose mirror is also compatible must be that path. Its bottom two blocks cover $[0,t]$ and its top two must cover $[h,n-1]$ by reflection. These intervals overlap, since $t=(p-\epsilon)/3\ge h$, and they are distinct. There must be exactly three blocks with the displayed lengths. Conversely they give an allowed path fixed by reflection. Hence every other inside-sign path is black and its mirror fails the same branch test. This explains the asymmetry even though the underlying gate itself is self-converse. [Blue word test](WORDS.md) · [Distance-two theorem](../metagraph_gate_journey_exponential_shell_20261130/README.md)

| Odd modulus | Gate order | Plus paths | Minus paths |
|---:|---:|---:|---:|
| 3 | 3 | 1 | 1 |
| 5 | 4 | 4 | 1 |
| 7 | 5 | 0 | 0 |
| 9 | 6 | 0 | 0 |
| 11 | 7 | 1 | 4 |
| 13 | 8 | 11 | 1 |
| 17 | 10 | 0 | 0 |
| 19 | 11 | 28 | 1 |
| 21 | 12 | 0 | 0 |
| 59 | 31 | 1 | 3,792 |
| 61 | 32 | 6,975 | 1 |

## What changes when signs alternate?

**One sign bit selects the blue incidence.** Fix an admissible prime $p>5$ and prescribe *any* schedule of signs, indexed from step zero. A path can start at 0 and must then ascend throughout, or it must use $t\to0$. Its compatibility is settled entirely by the sign when departing from $t$. At any other source both numerators are nonzero, except for the outside pole which lies off the board, and every nonzero target is accessible. Thus a schedule and its pointwise negative partition all the possible paths in the union of the two fixed-sign families.

For the increasing path the departure from $t$ is step $t$. For the inside blue path its final block has length $h$, so it leaves $t$ at step $n-h-1=t$ as well. Consequently every schedule selects **exactly one** blue incidence. The sign at this one common step decides between the return to transitive and the exit to blue distance two. With alternating signs $t$ is even, so the **initial sign** decides. The counts of black paths can nevertheless change. At modulus 11 the two strictly alternating schedules give 3 and 2 paths (starting plus and minus respectively); at 13 they give 6 and 6.

**Composite moduli still fail when every sign is free.** Multiples of three have the same two-target obstruction as before. In the other composite cases, a step into 0 must use the inside pole $t$ or start at zero and ascend throughout. Every ascent $x\to x+1$ with $p\mid x+1$ fails for both signs, for the smallest prime $p\mid q$. There are at least two such failures among the first $t$ ascents whenever $t\ge2p$. This holds for all composite $q$ coprime to 6 except 25: for $p\ge7$ use $q\ge p^2$; for $p=5$ the next possibility is $q\ge35$. The unrestricted-sign interval recursion in the certificate gives zero at 25 too.

On a prime whose powers of two form a proper subgroup, choosing signs can change existence. At **7** neither fixed sign, nor either strictly alternating schedule, gives a traversal. Free signs give exactly three. One integer witness is
$$
 213\xrightarrow{-}319\xrightarrow{-}239\xrightarrow{+}359\xrightarrow{+}539,
$$
with halving counts $(1,2,1,1)$ and residues $(3,4,1,2,0)$. At **21** the two-target obstruction persists for every sign schedule. These two moduli have different dynamical explanations despite both being forbidden ordinary Hamilton-path **counts**.

## The ordinary tournament counts reached by these blue paths

The number of compatible residue paths and the number of **all** Hamilton paths in the next tournament are separate observables. The prior three-run formula computes the latter. For outside sign it is 1. For inside sign write $(h,b,h)$ for the selected blocks. At admissible primes $p>5$ we have $h,b\ge2$ and the formula simplifies to
$$
       H_{\rm next}=1+2^{b+h}+2^{2h-3}3^b-2\mathbf1_{h=2}.
$$
The ternary factor counts the middle vertices eligible for either of two increasing strands or neither. [Three-run packing proof](../blue_gate_spectrum_20261117/README.md#3-a-three-run-family-with-actual-7p-witnesses)

At $p=6u-1$ the selected composition is $(u,u+1,u)$ and at $p=6u+1$ it is $(u+1,u,u+1)$. When both primes are admissible and $u\ge3$, the larger modulus therefore produces exactly $12^u/8$ additional ordinary Hamilton paths at blue distance two. At 11 and 13 the boundary term gives **85 and 105**. At 59 and 61 the totals are **23,221,108,737 and 30,960,779,265**. This implication for a given pair makes no claim about how often such twin primes occur.

Run `python3 -B WALK.py` and `python3 -B ORDER.py`. The former uses interval dynamic programming with a literal permutation control at small orders and constructs the 11-modulus integer lift. The latter checks the small-prime portion of the all-prime proof.
