# Physical negative-debt cap for uniform rounded Collatz words

2026-12-24. Combines the [deep-negative common reverse tape theorem](https://github.com/eliottcassidy2000/each-problem/commit/b88d6cfdc5493a92b822e5a99465c04d9e9ece21), the history-cap carry range in the [all-cap linear reset](https://github.com/eliottcassidy2000/each-problem/commit/1eb34d848f9f5bd476a2b09d26299748aaae2bdc), and the [exact Haar-intercept translation convolution](https://github.com/eliottcassidy2000/each-problem/commit/4f3b43f1902cf1ff8ef5e1478b9b27620365da3a). This is an actual physical-source probability result for the **negative side** of the rounded endpoint-and-count controller. No positive-side cap or ordinary Collatz theorem is claimed.

Let (s_t,B_t) be the rounded relative transducer started at (0,0), driven by independent uniform e_t in {0,1,2}. Let H_r=max_(0<=t<=r)(-s_t,0). Then

    H_r = O(r^(2/3) (log(r+2))^(1/3))

outside an event of probability O((r+2)^(-5)). Constants are absolute. The proof keeps the actual physical digit law and a record event as a *subprobability*, not a normalized conditional law that might concentrate on rare states.

## 1. Record-state min entropy on a shorter dyadic bank

For integers t,h>=1, define E_(t,h) as s_t=-h and s_u>=-h for all 0<=u<=t (the state is on its past negative record, not necessarily the first visit). Necessarily t>=h. At terminal debt -h with full integer carry b, all length-h inverse ancestors share the same rounded word, uniquely obtained by the auxiliary ceil(4Z/3) recursion of the common-tape theorem. Therefore

    Pr(E_(t,h), B_t=b) <= 3^(-h).

Indeed the last h actual input digits must equal the specific word determined by b. This does not require independence between the state and the last digits. On E_(t,h) the history-cap bound gives -2<=B_t<=5*3^h. For k<=floor(h log_4 3), every residue class mod4^k contains at most 5*3^h/4^k+O(1) such integers. Hence

    Pr(E_(t,h), B_t mod4^k=b0) <= C*4^(-k)   for every b0.

This is a bounded-density domination of the ENTIRE record subprobability on a smaller precision bank, with absolute C. For the full bank k=h, the entropy-deficit obstruction remains valid; there is no contradiction. We only use k=floor(h/2) below.

## 2. The next actual block is controlled at a record

Starting from s_t=-h, none of the next k<=h steps can cross into positive debt. With initial B Haar modulo4^k and Q=3^h fixed, condition on any *one fixed* next rounded word of length k. The negative chart conjugates to the positive chart via (q,b)=(Q^-1,B/Q); its exact translated-tape identity says all k physical parity pairs are the ordinary T² pairs from b-q A_e. Translation preserves Haar, and the ordinary parity-vector map is bijective on the dyadic input bank. Thus those 2k binary parities are independent fair bits. Equivalently, the cumulative pair debt is a centered walk with independent increments in {-1,0,1} of probabilities (1/4,1/2,1/4).

The real future e digits are independent of the history up to t. The initial record subprobability is bounded by C times Haar on the sufficient low-digit bank, so for k=floor(h/2)>=1 and any u>0,

    Pr(E_(t,h), max_(1<=j<=k)|s_(t+j)-s_t|>=u)
          <= 2C exp(-u²/(2k)).

This follows from the stopped exponential martingale for the formal independent increment walk and the bounded-density comparison. In particular we did not assume Haar on the physical full carry, or fair actual parities directly. If t+k exceeds r, extend the independent digits; this only enlarges the tested event.

## 3. Chaining negative records

Choose u_h=ceil(4 sqrt(h log(r+2))). Union the last bound over all t,h<=r with h>=2. Since k<=h, failure probability is O(r² (r+2)^(-8))=O((r+2)^(-6)). On the complementary event every record visit at depth h takes more than floor(h/2) steps before reaching depth h+u_h (or greater).

Let H=H_r. If H is smaller than a sufficiently large multiple of log(r+2), the result is immediate. Otherwise begin at the first visit to depth h_0=ceil(H/2) and successively take first visits to h_(i+1)=h_i+u_(h_i), as long as the latter is at most H. All such first visits are record states. On this half-range, each level increment is at most C_1 sqrt(H log(r+2)), and each pair of successive visit times is separated by at least c_1 H steps. There are at least c_2 sqrt(H/log(r+2)) increments once H exceeds the stated multiple of log(r+2). Summing the separated time intervals gives

    r >= c_3 H^(3/2)/sqrt(log(r+2)).

Rearrangement proves the claimed cap. This argument handles adaptive record times by a prior union over deterministic time/depth pairs, without imposing a possibly highly biased first-hit conditional measure.

## 4. What is missing on the other rail

The positive reverse chart is different: [its inverse paths satisfy a ternary congruence but retain all three rounded choices](https://github.com/eliottcassidy2000/each-problem/commit/ee1051d78b41f47f68d8a0167ba29041175c2062). Accordingly the common-word min-entropy step does not immediately transfer to positive records. The asymmetric reset theorem needs both negative and positive excursions sublinear on a subexponential fraction of tapes, so the return-growth-rate-three question is not yet settled. The [negative-row saturation result](https://github.com/eliottcassidy2000/each-problem/commit/1cbd2f349f374be9c4ef78b22ca0c31a93e63711) is compatible with the cap: reachability of every carry does not imply that the forward probability concentrates on adverse carries.

Archive crosswalk: [root transport and first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [primitive reverse lattice](https://github.com/eliottcassidy2000/math/commit/3759a0b75c37a540c56bd7988eb7120ce82ebb60), [composite digit filtration](https://github.com/eliottcassidy2000/math/commit/2f558a21b9534c69772b239ab3033d97995bf6be), [retained lift gates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/2026-12-24-retained-lift-gates-and-physical-source-fences.md). The decisive operation is truncation to the correct dyadic bank at a named record, preserving the genuine input-word constraint. This avoids both full-Haar assumptions and an invalid inference from aggregate reverse-path counts to forward probabilities.
