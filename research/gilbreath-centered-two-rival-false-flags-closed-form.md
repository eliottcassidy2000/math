# A closed read formula for one loss word against two rivals

**PROVED** for once-only binary coordinate queries with adversarial errors. **FINITE-EXACT** for the application to the named four-class, 562-reserve shift-15 model. No claim about primality at the ten endpoints.

## Two-rival theorem

The required output separates the center word C from two rivals A and B; it need not distinguish the rivals. Complement coordinates to make C zero. Discard constant coordinates. Let s count physical coordinates where both rivals differ from C, and a,b where only A or only B differs. A coordinate cannot be queried twice. At most t answers are false.

Feasibility is exactly s+a,s+b >= 2t+1. Put L=2t+1 and F=L+max(0,L-s). The optimal fixed cost is F and the optimal adaptive cost is

    min(F, 3t+2).

In particular, adaptation helps exactly when s<t, by t-s queries. For one lie this distinguishes a three-bit single comparison from the two-band five-versus-six effect; with two lies the individual comparison has a five-bit threshold again.

**Fixed queries and feasibility.** A Hamming ball of radius t around C intersects that around a rival iff their projected distance is at most 2t. This proves the feasibility obstruction even for adaptive querying, since a common report on the whole menu can answer any strategy. Otherwise take min(s,L) shared coordinates and complete both distances to L. Any fixed exact bank must meet both distances, proving optimality.

**Adaptive upper bound.** The fixed strategy is already available. For s<L, query the shared coordinates first, stopping if C or both rivals are excluded. If u answers were 1 and z were 0, the remaining lie budgets are h=t-u for C and j=t-z for either rival. Query the A-only coordinates until C is excluded or A is excluded. In the second case j+1 zeros and i ones have been seen, with i<=h. For C and B those i ones spent i lies in both budgets. If B has not already been excluded, at most h+j+1-2i B-only queries now separate C and B. Each side has at least h+j+1=L-s coordinates available. The total is at most s+h+2j+2=3t+2-z, including the cases of earlier exclusion. If s>=L, use L shared coordinates.

**Adaptive lower bound.** If s>=L, the adversary can keep a fixed pair possible until L distinguishing reads, even letting all other answers be truthful. Suppose s<L. Initially answer 1 on the first t shared queries and 0 on other queries. If t shared coordinates have been queried before or at the first rival exclusion, continue this rule. Then C remains possible, and excluding both rivals requires c+a' >= L and c+b' >= L, where c,a',b' are the actual numbers of the three query types used. Since c<=s, the cost is at least 2L-s. Otherwise the first rival excluded, say A, must have seen t+1 A-only zero answers: the shared ones have spent no A lies, and B-only zeros agree with A. Let c<t be the number of shared queries at that moment. For the rest answer 1 on the next t-c coordinates distinguishing C from B and then answer 0 there; answer truthfully elsewhere. C stays possible and B cannot be excluded before the total reaches L distinguishing queries. All t+1 A-only reads already spent are outside that pairwise difference. This branch costs at least L+t+1. The two branches prove the claimed minimum.

## Why there is no four-way radius test in the six-read profile

The [optimized four-class frontier and replay](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) gives four dangerous true loss words. Denote four-bit killed-class masks in decimal, using the source's order. The words and masks are:

| Word | Lost flags | Kills |
|---|---|---:|
| A | 3, 5, 11, one guard at 46 | 13 |
| B | 5, 17, two guards at 161 | 5 |
| C | 3, three guards at 64 | 14 |
| D | 3, 41, two guards at 37 | 12 |

A union of masks is 15 iff it contains {C,A} or {C,B}. In fact class 0 works when C is excluded, and class 1 when both A and B are excluded. D and every nondangerous world are compatible with either such answer in the corresponding transcript. Thus this is exactly the two-rival decision problem, not full recovery of the loss set.

The shared discriminators are 5 and the three guards at 64. The A-only discriminators are 11 and the guard at 46. The B-only ones are 3, 17, and the two guards at 161. Hence (s,a,b)=(4,2,4); the exact read counts for t=0,1,2 are 1,3,6, both fixed and adaptive. At t>=3 no reader works (the shorter conflicting pair differs in just six positions). All eight optimal fixed six-read banks consist of the four shared flags, one of the two A-only flags and one of the four B-only flags. Removing any shared flag while keeping the rest makes both optima seven at t=2. Equal columns keep their multiplicities: collapsing the three 64 guards to one instead makes even full observation fail at t=2.

## Scope and hostile case

The relevant object is the hypergraph of *minimal families with no common surviving answer*, not the graph of ball intersections. Pair tests suffice here because its only edges are the two named pairs. This does not generalize to arbitrary four-class profiles. For example, assign four words 000000, 111100, 110011, 001111 four masks each killing a distinct single class. Every pair of radius-two balls intersects. Still no report belongs to all four: each coordinate has two zeros and two ones, so the total distance to the four words is always 12. The four-way obstruction cannot be inferred from pairwise intersections.

The exact recurrence that consumes one of s,a,b and decrements the remaining lie budgets of the disagreeing words matches the theorem over 5,206 capacity tuples: t=0..5, s=0..2t+3, and a,b=0..2t+2. The argument retains the archive distinction between [a residue path and its bounded named lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md): here the sidecar is the stock of physical sites behind each truth-column type. The result prices a read interface, not the existence of the underlying prime packet or the infinite Gilbreath wall.
