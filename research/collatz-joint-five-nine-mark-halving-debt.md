# The joint mod-5/mod-9 Collatz clock and bounded halving debt

**PROVED for finite address language and for bounded-debt starting heights.** On either signed rail the two table marks share one budget. Tracking their switches in one automaton gives an exact shortcut-length growth rate 1.4420248058…, or dyadic exponent 0.5280959822…, at zero debt. For fixed debt D, at most O_D(X^0.5280959822… (log X)^D) odd starting heights in any translated interval of length X can have total debt at most D. The ellipses denote the exact constants below. There is no claim that an escaping orbit must have bounded debt.

## 1. Joint budget and exact switching law

Continue [the larger-modulus loss bound](collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md) and the [joint seam phase blocks](collatz-signed-multiplication-table-joint-seam-law.md). For an odd magnitude n on sign s, use z=s(4n+s)=4sn+1. One odd-to-odd step with valuation j=v₂(3n+s) sends z to

    z' = 1 + (3z+1)/2^j.

A mark q means q divides both z and z'. The necessary exponent condition is 2^j=-1 mod q: hence j=2 mod 4 for q=5, and j=3 mod 6 for q=9. The marks cannot occur on the same hop. Define the integer debt of the hop by

    j−1 − 1_{5-mark} − 2·1_{9-mark} >= 0.

This is one charge, not two independent loss tests. For example, on a nonrepeating orbit after N odd hops the valuation sum is at most N log₂3 + O_seed(1) by the [summable signed carry](collatz-symmetric-log-barrier-removes-iterated-log-loss.md) and positivity of the endpoint. Thus N_5+2N_9+debt <= (log₂3−1)N+O_seed(1).

At zero debt the only allowed hops are unmarked j=1, a marked j=2 at 5, or a marked j=3 at 9. For two consecutive *marked* hops of types 5 then 9, there must be **exactly one** intervening unmarked hop. Indeed any marked j=2 lands at z'=2 mod 3. The next j=1 brings z to 0 mod 9; after a second j=1 the residue is 6 mod 9 and stays there as long as j=1. In the opposite direction, after a marked j=3 landing at residue r mod 5, each unmarked j=1 acts by r → −r−1. To enter the next 5 mark, the number of unmarked hops must be even when r=0, odd when r=4, and is impossible otherwise. These tests are sufficient for the stated finite subwords when the valuations are specified; they are not certificates of persistence on an integer orbit.

## 2. One time-weighted automaton, exact rate

Modulo 45 use the residue z and the update above, with 2^{-1}, 4^{-1}, 8^{-1} equal to 23,34,17. Give each edge weight t^j because its shortcut duration is j. The zero-debt graph's nontrivial recurrent component has the following internal arcs (superscripts here denote j), and the only other recurrent components are a j=1 two-cycle {6,33} and a j=1 loop at 42:

    0: 24^1, 35^2, 18^3
    24: 15^1
    35: 9^1, 5^2
    18: 36^3
    15: 24^1, 35^2
    9: 15^1, 27^3
    5: 9^1, 5^2
    36: 9^3
    27: 0^3

This list is obtained by taking all 45 residues and applying j=1,2,3, retaining j=2 iff z and z' are both 0 mod 5 and j=3 iff both are 0 mod 9. Reachability gives the components.

At the distinguished state 9, the first-return generating function is

    R(t) = t^15 + (t^4+t^9)/(1−t²)^2.

For the j=1 departure through 15, the loop 15→24→15 and the loop at 5 give the t^4/(1−t²)^2 term. For the j=3 departure via 27 to 0, either follow the j=3 chain back to 9 (total duration 15), or go via 35 and its optional 5 loop, with the possibility of first taking the route through 24,15. The latter two routes sum to t^9/(1−t²)^2. Any path in the component avoiding state 9 has polynomial, not exponential, count at length k: only the two separated j=2-duration loops can delay its exit. A path that visits 9 is therefore a prefix to the hub, a sequence of first returns, and a suffix away from the hub.

The unique t_* in (0,1) with R(t_*)=1 is 0.69346934666…. The pole of 1/(1−R) is simple there, and there is no other pole on its circle: the first-return durations have gcd 1 (in particular 4 and 9 occur). Prefix and suffix generating functions are analytic on that circle. Thus the number of length-k walks, with length measured in shortcut steps, is Theta(t_*^(−k)). Since each fixed start residue is deterministic given the word and there are only 45 start residues, the same exponential estimate holds for the number of distinct valuation words with a zero-debt lift.

Every finite valuation word and every specified admissible mod-45 head are simultaneously realizable by infinitely many positive odd heights, on either rail. For prescribed j_1,…,j_l, the shortcut parity string is concatenated blocks 1 0^(j_i−1), with an additional 1 at the final odd landing. This is one dyadic class modulo 2^(1+Σj_i); the head equation z=4sn+1 independently specifies a mod-45 class. Thus the automaton counts genuine finite-address compatibility, not just a formal modular shadow.

## 3. Allow a bounded number of extra halvings

For a word with total debt at most D, delete the at most D positive-debt hops and treat the intervening zero-debt runs as separate automaton walks. Each deleted hop has j<=D+3. Choosing its clock location contributes at most O_D(k^D) possibilities for all deleted hops. For any fixed lengths of all runs the product of their counts is O_D(t_*^(−k)) by §2. Thus the number of eligible duration-k words is O_D(k^D t_*^(−k)).

For the interval bound, take k=floor(log₂ X). Any odd starting height whose future has debt at most D has a complete hop prefix of length between k−D−2 and k, since no hop is longer than D+3. A prefix of this length determines a dyadic class and accounts for O_D(1) candidates in the interval. This yields the claimed bound, with exact dyadic exponent −log₂t_*. This is a count of starts satisfying a specific joint low-debt condition, not of all divergent starts.
