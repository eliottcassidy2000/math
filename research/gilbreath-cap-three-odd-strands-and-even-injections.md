# A cap-three wall needs two channels: odd strands and even injections

The [cap-two first-hit theorem](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) makes height two a phase-gated XOR register. The [four-tournament contact atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) says to retain the input pair, not just its XOR. This gives an exact weaker interface for base Gilbreath: a right column eventually capped at three, followed by two distinct marked tests. It does not assert that those tests hold on the infinite prime tape. The [cyclic cap-three theorem](https://github.com/eliottcassidy2000/math/commit/a990fe0fee8a03a8722af3552a398c0a511d0aca) is a related but separate retirement result with a periodic boundary.

In a capped strip let p_i(t) be parity, E_i(t) the height-two bit, and O_i(t) the height-three bit. The local K4 plaque has its four marked vertices at heights 0,1,2,3, read as (parity, upper bit). A parent's upper bit never suffices without its parity:
* Two even parents: the child is even and E is XOR of the two E marks.
* Two odd parents: the child is even and E is XOR of the two O marks.
* Mixed parents: the child is odd and O equals O of the odd parent AND NOT E of the even parent.
These follow by subtracting the two integer representatives in {0,1,2,3}; they are not a claim that an unmarked tournament composition implements the AND gate.

## Channel 1: height three traces a unique odd route

At an odd child, follow the odd parent until reaching the initial row or the prescribed right column. The child's O bit equals the input source's O bit times the product of the no-E gates on all even siblings along that route. A single height-two sibling kills the height-three signal. Thus ruling out height three at the left wall needs only these forced odd routes, not absence of height three throughout the strip.

## Channel 2: height two is the old phase-gated transfer plus odd-pair injections

Let J_i(t+1)=1 when the parents at (i,t),(i+1,t) are both odd and have unequal O marks. The even register obeys, over F2,
```
 E_i(t+1)=(1+p_i(t))(1+p_(i+1)(t)) (E_i(t)+E_(i+1)(t)) + J_i(t+1).
```
The homogeneous transfers from the initial row and prescribed boundary are exactly the previously proved cap-two ones. An injection at an interior site (j,s) contributes to left time t precisely when j<=k=t−s<L(s) and binom(k,j) is odd, with L(s) the first odd column at time s. This is the same even-prefix gate: there are binom(k,j) allowed routes when the prefix is even, and none otherwise. Add all marked injection and boundary contributions by XOR. In a run of odd cells, the injections are only the boundaries of the height-three subruns. For an isolated height-three cell with odd neighbors, its two injection positions j−1,j have merged coefficient binom(k+1,j) by Pascal, whenever both positions are interior. This keeps the paired K4 marks until they meet rather than treating each as a separate loss.

If a fixed actual prime column were eventually capped at three, the prime-column parity result supplies infinitely many ones and forces all columns to its left into the same cap, exactly as in the cap-two argument. In this regime, the two exact tests are: no surviving O strand to the left, and vanishing E XOR there (plus the finite earlier rows). Unlike a cap-two hypothesis, this allows height three to occur along the boundary indefinitely and height-two injections to recur in the interior. Showing either acceptable contact pattern or even the eventual cap-three hypothesis for the actual primes remains open.
