# A polynomial-time exact repair for two matched paths

Given a permutation of size \(n\) with arbitrary real weights on its matches, the heaviest subsequence in which every point has an empty open quadrant can be found in \(O(n^5)\) time and \(O(n^4)\) working space (value only). In the [two matched paths model](https://github.com/eliottcassidy2000/math/blob/d390f316cfdee611d4b2bfd84dd23280b9b1e0c3/05-knowledge/results/random_two_path_registration_sharp_planar_retention.md), this finds a maximum-weight planar repair, without a bound on the number of deletions.

## Four registers, two for promises and two for observations

Sweep points in increasing horizontal order. Each retained point chooses one of the four quadrants as its certificate. Maintain the registers
\[
 (L,H,U,D)=(\text{least retained height},\ \text{greatest retained height},
 \ \text{least NE-certificate height},\ \text{greatest SE-certificate height}).
\]
Use sentinels \(+\infty,-\infty,+\infty,-\infty\) initially. After rank compression there are \(O(n^4)\) such states at a sweep step.

At a new point of height \(y\), skipping makes no change. To retain it, first require \(D<y<U\). This keeps every earlier east-facing promise: a NE point forbids anything higher on its right and a SE point forbids anything lower. Choose a certificate as follows:

- NW may be chosen if \(y>H\).
- SW may be chosen if \(y<L\).
- NE may always be chosen and updates \(U\) to \(\min(U,y)\).
- SE may always be chosen and updates \(D\) to \(\max(D,y)\).

In every retain transition also set \(L\leftarrow\min(L,y)\), \(H\leftarrow\max(H,y)\) and add the point's weight. Keep the best prefix weight per resulting state. Use rolling arrays for the value, or record transitions to reconstruct a subsequence. The strict tests use the permutation assumption (distinct heights).

## Exactness

The west-facing tests certify the entire west quadrants at insertion time; no later point can enter them. The east-facing tests certify the analogous future quadrants by induction, since each later retained point respects every pending east promise. Thus every accepted path of the dynamic program yields a legal result. Conversely choose one truly empty quadrant for each point of any legal subsequence. Its labeled sweep meets precisely these tests, so the dynamic program considers it. The four retained measures therefore form a sufficient state; no geometric crossing decisions or past chosen subset need to be kept.

The previous five-way obstruction branching is still attractive for small deletion budgets; four-register optimization is polynomial even where the optimal deletion budget is linear. This is exact planarity in the square-permutation model, not unit-distance embeddability.

## Faster implementations

Every retaining transition writes the incoming rank \(y\) into at least one register: a west flag writes a new record into \(L\) or \(H\), and an east flag writes a strictly tighter bound into \(U\) or \(D\). Enumerate only these \(O(n^3)\) output states per step, and distinguish the finitely many cases \(y<L\), \(L<y<H\), and \(y>H\) (plus the empty state). For each case, the old states mapping to a prescribed new state form an axis-aligned box: a register has either stayed fixed, so its old rank is specified, or been replaced by \(y\), so its old rank only satisfies an interval comparison. For example, a NW move with nonempty past fixes old \((L,U,D)\) and queries \(H<y\); an interior NE move fixes \((L,H,D)\) and queries \(U>y\). The \(D<y<U\) legality check supplies any remaining interval constraints.

Store the best old weight at each state in a four-dimensional range-maximum structure supporting point increases. Skips need no update. Compute all maxima for the current point before publishing any new states, so a point cannot be used twice. A dense product of segment trees uses \(O(n^4)\) space and \(O(\log^4n)\) time per box query or point increase; this gives \(O(n^4\log^4n)\) time overall. One can store an argmax and persistent predecessor with each improvement to recover the repair. As a check, the direct four-register recurrence agreed with enumeration on 256 weighted eight-point instances, including negative weights.