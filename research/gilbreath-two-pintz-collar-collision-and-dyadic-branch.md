# Two Pintz collars: exact collision, dyadic parity, and one binary-tail branch

[Littlewood's genuine-prime hot diagonal](https://github.com/eliottcassidy2000/math/blob/fc9d2ce1a4fd7565df40486644e404b4bcaccccb/research/littlewood-gilbreath-pintz-two-collar-quantitative-hot-diagonal.md) uses [Pintz, Theorem 2](https://arxiv.org/pdf/1406.2658#page=11) to rule out a uniform fixed-width reset. Track both shoulders up to their **first common cell** instead. This gives an exact local seam read and an input to a binary-suffix budget. Neither is a proof about the infinite leading wall.

Write the normalized gap block as (G,b₀,…,b_(k−1),J), let D denote adjacent absolute difference, and set
     
    L = Σ_(s=0)^(k−1) (D^s b)_0,
    R = Σ_(s=0)^(k−1) (D^s b)_last.

The two paths compare a live collar with the successive left or right endpoints of the shrinking interior. They use subtraction (with the collar on the larger side, allowing equality) at **every** pre-collision step iff G≥L and J≥R: the endpoints are nonnegative and the partial sums of erosion increase. Then the first collision value is exactly

    C = |J − G + L − R|.

All k+1 values of either incoming path are available from the endpoint partial sums. If B=max b_i, this clean comparison holds whenever both collars are at least kB, and |L−R|≤(k−1)B because the last interior row is shared. The latter is sharp over nonnegative interior tapes, by a single height-B spike at one end. For the genuine Pintz blocks B and k are bounded in terms of the chosen cluster parameter, whereas both collars grow. The result sets up an exact test for a cold first collision: C≤1 iff J−G lies within distance 1 of R−L. The theorem on prime gaps provides no information that forces this match of the two collars.

## A dyadic interface drops one binary branch

Even without the clean comparison assumption, reducing the absolute-difference array modulo 2 gives the Pascal stencil. At the first common cell the parity is

    G + J + Σ_(i=1)^k binom(k+1,i) b_(i−1)  (mod 2).

Equivalently, in the clean model this is the parity of J−G+L−R, and the equality follows directly by summing the interior Pascal rows (hockey-stick identity). By Lucas's rule, the number of live interior bits is 2^popcount(k+1)−2. Thus the interior is completely invisible to the collision parity exactly at dyadic depth k+1. This does not say the interior is invisible to the integer value.

Suppose the old edge after the left-collar cell is already a binary tail with s ones, and only a range for J is known. Intersect the range with J≥R. The new entering driver is x=|J−G+L−R|, not J. Among allowed integer J its maximum is at a range endpoint; the terminal binary condition for all allowed J is precisely x_max≤s+1. If the collar parity is also fixed and the depth is dyadic, all feasible x have the same parity. On that parity the [exact tail residual count](https://github.com/eliottcassidy2000/abstract-structures/blob/be38cbd7cb63467c76f1d26483773b6daf8592c8/research/gilbreath-two-tail-reads-sharp-aftershock-budget.md) is nonincreasing in x, including x=0,1. So only the largest feasible driver matters, not both parity branches. This is a conditional local handoff to the [multi-aftershock invariant](https://github.com/eliottcassidy2000/abstract-structures/blob/cf727f18e998456f91ffcc5d6f26a6530672b237/concepts/exact-vs-noisy-traces/gilbreath-binary-tail-multishock-two-extreme-branches.md): it requires an actual binary suffix contiguous to the collar and a cap on J.

## Genuine-prime check

Take all consecutive gaps between odd primes below one million. The exact clean rule was checked at seven lengths, k=2,3,4,5,7,8,15, on respectively 12,039; 5,473; 2,462; 1,335; 486; 305; 43 blocks. At dyadic collision depths 4,8,16 there were respectively 2,772; 211; 21 opposite-parity collar blocks, but only 717; 68; 9 first-collision ones. For an explicit clean but nonunit collision, start at prime 211 with half-gaps (6,2,1,2,3); L=R=3, and C=3. The two sides can have opposite parity and still fail to reset locally. This is a real consecutive-prime block, not a counterexample to the leading conjecture. Pintz does not prescribe dyadic k+1.

Archived mechanisms: [guarded computation](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggests using exact path survival rather than only an interior cap; [across-fold seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggests comparing the two wings at their first join; [one marked height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) cautions that independent local bounds do not pay for the joint integer comparison. The join is now exact; controlling the genuine collar mismatch and the contiguous tail through arbitrary prime depth remains open.
