# The cheapest raw witness of a nonsilent Gilbreath suffix

[Dyadic refinement](./euler-gilbreath-sparse-height-anytime-lane-certificate.md) certifies the number of odd drivers by naming odd disjoint blocks. If the height test needs exactly one odd driver, it need not name its block. This gives a different optimum: the cheapest set of actual raw bits whose readings rule out silence among all binary completions. It can cost exponentially fewer bits than any certificate requiring a named odd dyadic block.

## Exact dual witness

Let N be a power of two, x the raw parity word in the backward endpoint indexing, and usable driver indices R through K-1, with R<=K<=N. For the full tail through N-1, the silent space C(N,R) is spanned by columns i -> binom(i,r) mod 2 for r<R in the inverse Newton transform. For a tail ending at K, use the puncturing onto indices <K (Newton is triangular). Let D(N,R)=C(N,R)^perp. Give raw bit i a nonnegative read-cost w_i, and set w_i to infinity if i>=K or if that bit is unavailable.

Then the exact offline minimum is
```
 min { sum_(i:v_i=1) w_i : v in D(N,R), dot(v,x)=1 }.
```
The support of v suffices by linearity. Conversely, if the readings on J do not extend to silence, their restriction is outside the projected linear space C(N,R)|_J, so a dual linear functional supported on J separates them. This is a certificate-size result for an already known tape, not a promise that an online observer can discover the cheapest support for the same cost.

The [weighted distance to silence recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/a037e87193e61e1b330781362c700c4a2deaeceb/abstract-concepts/gilbreath-pascal-weighted-silence-linear-recursion.md) minimizes flips in the *primal* space. Here we minimize the support of a violated *dual* test. They answer different questions.

## Linear-time weighted algorithm

Write H=N/2. If R<=H then C(N,R)={(u,u):u in C(H,R)}, so dual pairs (a,b) satisfy a+b in D(H,R). If R>H then C(N,R)={(u,u+z):u arbitrary, z in C(H,R-H)}, so a=b and a in D(H,R-H). Addition is binary.

Give each local coordinate a cost table A_i(s,p): s says whether its dual coefficient is selected, and p is the parity contribution on the observed tape. Initially A_i(0,0)=0, A_i(1,x_i)=w_i, and all other entries are infinite. Pair the two halves. In the first case, for each new bit s and parity p, minimize over a+b=s and p_1+p_2=p the sum A_i(a,p_1)+A_(i+H)(b,p_2). In the second case use a=b=s with that same parity sum. Recurse on H with R unchanged or reduced by H respectively. At N=1, if R=1 only coefficient zero is legal, otherwise either coefficient is legal; return the cost with parity contribution 1. Save the minimizing choices to list the required bit addresses. There are O(N) constant-size transitions and O(N) storage. Exhaustive comparisons against every dual vector matched 2,400 weighted and punctured cases at N=1,2,4,8 (every raw word and threshold, with a deterministic schedule of unavailable and unequal-cost reads).

## An explicit unbounded gap versus a named dyadic block

Take N=2^m with m>=2, K=N and R any power of two at most N/2. Give all reads unit cost. Let x have its only 1 at k=N-2. The silent words are exactly arbitrary words of period R truncated at N. Read k and k-R; their unequal bits certify nonsilence. A single raw bit never suffices because constant silent words realize either reading. So the exact price is two.

The named aligned block [a*2^l,(a+1)*2^l) has parity supported on raw indices b*2^l+2^l-1 for b submask a. Since k is even, every block with l>=1 reads zero parity. A named singleton driver reading odd must have index r containing k as a submask. Its raw parity needs at least 2^popcount(k)=N/2 physical bits, with equality at r=k. Thus the best raw support for a named odd block costs N/2, even though two bits already certify that some usable driver is odd. E.g. with N=8 and R=1, bits 4 and 6 suffice, but naming an odd block costs four reads. The two-bit witness need not identify which driver was odd.

## Archive transfers and scope

- [Kummer fixed-bank erasure parity](./gilbreath-kummer-fixed-bank-erasure-parity-budget.md): a fixed acquisition bank and a shortest separating test are different optimizations. The dual proof characterizes a known-tape certificate, not an error-tolerant universal acquisition bank.
- [Integral observers and root arrangements](../05-knowledge/results/session63_integral_observers_root_arrangements_20261025/PROPOSED_UNIFYING_THEORY.md): observability belongs to the retained quotient. Here the observable is merely nonsilence, so naming the individual driver throws away the advantage.
- [Incidence wiring](../05-knowledge/results/incidence_wiring_20261023/README.md): shared inputs have to be combined with their exact incidence rather than treated as separate reads. The twin halves here combine by XOR in the annihilator and by equality in the other branch.

This can pay one odd-driver obligation under an independently proved height/reset premise. It does not find that premise or prove a uniform count on the prime tape.
