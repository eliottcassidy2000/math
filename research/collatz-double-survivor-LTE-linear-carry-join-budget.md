# The physical catch-up compiler has a linear bounded-carry suffix, independent of past length

Upgrade of [constant bulk join refinement](https://github.com/eliottcassidy2000/math/commit/d77ebdda96520923b2a4f504780e78564bc8271f), using [Hadamard's LTE physical affine catch-up](https://app.slack.com/archives/C0CR5PHT4LR/p1798248813084459) in place of the rational denominator exhaustion. The improvement is from quadratic to linear dependence on the bounded carry mark K.

As above, take paired length-L prefixes at integer gap d, both first-descent survivors, with both terminal surpluses h−pL,g−pL∈[0,K] and both shifted normalized affine carries ≤K. In ordinary unshifted maps (3^h n+C)/2^L, their normalized intercepts c=C/3^h and c'=D/3^g are in [0,K+1]. The LTE compiler consumes at most 3.5 |h−g|≤3.5K further bits to make the two odd counts equal, using actual compatible refinements. Denote its duration by T.

A catch-up suffix of any bits changes an unshifted normalized intercept by
  sum_{new odd steps j} 2^j/3^(H_(j+1)).
For j=L+i, since the prefix had slope ≥1 and odd count is nondecreasing, each term is at most 2^i, so each intercept after the catch-up is in [0,K+1+2^T]. The shared terminal homogeneous slope is at most 3^K (3/2)^T. At that point the two actual affine maps on their common refined cylinder have the same slope and the endpoint difference is constant:
  |Delta| ≤ 3^K (3/2)^T (|d|+K+1+2^T).
The balanced contraction therefore costs O(log(2+|Delta|))=O(K+log(2+|d|)) bits. Hence the *entire* suffix has a universal bound
  **B ≤ C(1+K+log(2+|d|))**, no L in it.

The [uniform carry and terminal-surplus exponential moments](https://github.com/eliottcassidy2000/math/commit/0a3170ab63ce5de27a8acdd1ab2b6ef81de4e953) and marginal union bound are unchanged: among J_L(d) double-surviving coarse cylinders, at most c1 exp(−c2K) A_L fail the four bounded marks. If J_L(d)≥eta A_L then choosing K=O(log(2/eta)) retains at least half that intersection, and one refined successful cylinder per retained coarse cylinder costs relative measure at least 2^(-B). The certified synchronous-join fraction is thus bounded below by
  c (eta/(2+|d|))^C'
for absolute positive constants (not an exponential in log²(1/eta)). It is a true count in each complete refined physical period. No assumption that the two starts, their phases or their actual terminal lifts are independent; the bounded surpluses/carries are precisely the sufficient marks used by the proof.

Do not confuse a lower bound on the join fraction in this finite double-survivor bank with proof of eventual joining of all integer pairs. No lower bound on eta for a positive even gap is asserted, and odd gaps already make the first-bit intersection empty. More importantly a hypothetical least counterexample could lie outside the typical bounded-mark set. The next hard task is to obtain a forced covering of its actual address, not only a density of possible refinements.
