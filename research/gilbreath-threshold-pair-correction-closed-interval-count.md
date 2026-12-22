# Closed duplicate-split count at the sharp alias threshold

[Euler's equality classification](https://github.com/eliottcassidy2000/math/blob/68e14561f86f93ce3a2e9cfa2e7a03f89ace31a5/research/euler-gilbreath-equality-two-split-alias-and-block-rigidity.md) shows that at δ=2q there are at most two distinct failing mixed transition splits. For u=T−1≥9, any such bank has precisely three equal disjoint visible neutral blocks, and every row buys its full block. The pair correction can therefore be evaluated from just the gap lengths, with no bank search.

Use u odd≥9, δ=4u−6, R=2u−3, M=3R, K=M+T, d=R+u+1 and b=u−2. If these sizes do not hold, there is no duplicate split at this threshold. Fix an unordered pair of disjoint consecutive ordinary transition triples A and B, neither containing ground. Each triple must have a contiguous interval of R neutral sites with its three transitions. The two neutral blocks must be disjoint. Remaining neutral sites are the third block, all rows outside the two triples buy it, and ground chooses b of its 2R physical lifts. All such banks pass isolating cuts because each site has at least three ordinary buys. Both mixed cuts have the same weight d−1, and their actual shores are unique by the equality theorem.

For a prospective triple i, let c_i be the number of neutral sites in its two internal gaps, L_i^0 and U_i^0 the lengths of its exterior left and right gaps, respectively. If a_i=R−c_i<0 the triple is impossible. Otherwise the exact possible number x_i of exterior left sites is the integer interval
```
p_i=max(0,a_i−U_i^0) ≤ x_i ≤ q_i=min(a_i,L_i^0).
```
If this interval is empty there are no choices. Its right extension has length a_i−x_i. Write N_i=q_i−p_i+1.

If the two triples are not adjacent in transition order, they have distinct exterior gaps, and every pair of choices is allowed: N_A N_B. If they are adjacent, relabel them so the clockwise right gap of A is shared with the left gap of B, of total length g. This is the only shared gap, since there are other transitions including ground. The two neutral blocks are disjoint precisely when
```
(a_A−x_A)+x_B ≤ g,
```
i.e. x_B−x_A≤h=g−a_A. Let F(z)=max(z,0)(max(z,0)+1)/2 on integers and
```
D(c)=F(q_A+c)−F(p_A−1+c).
```
The allowed pair count is
```
D(h−p_B+1)−D(h−q_B).
```
Indeed for fixed x_A the number of eligible x_B in its interval is (x_A+h−p_B+1)_+−(x_A+h−q_B)_+; summing is exactly the displayed triangular difference.

Multiply the pair count by binom(2R,b), then sum over unordered pairs of disjoint transition triples. This is the **exact correction to add back** after subtracting the per-split failed-bank counts from the isolating-pass count. There is no triple term, and no duplicate counting within a pair, because the two neutral blocks and the bought ground lifts determine one bank. The formula applies only at the alias equality and u≥9; u=7 has a singleton common row and requires its own nonuniform correction.

Example T=10 gives u=9,R=15,K=55,d=25,b=7. Choose two adjacent triples with 13 internal neutrals each, and 2 each in the left, shared and right exterior gaps; place the remaining 13 neutral sites among the other transitions' gaps. Each triple has three endpoint options x_i=0,1,2, but the condition is x_B≤x_A, so six instead of nine pairs work. The designated triple-pair contribution is 6·binom(30,7)=12,214,800 banks. This is a pair contribution, not necessarily the full correction for that entire cyclic layout.

The triangular correction was checked independently by iterating finite integer ranges. Archive transfers: [integral tensor leg separation](https://github.com/eliottcassidy2000/math/commit/80020bcc600c79db3303695133eefe03e1542849) suggests matching the common interval before contracting its two named sides; [square and honeycomb periodic duals](https://github.com/eliottcassidy2000/math/commit/5cdddaee828efe4f18f8715796e3b9b0582bec46) distinguish disjoint boundary flags from a genuine shared gap; [primitive quintic mirror-pair identities](https://github.com/eliottcassidy2000/math/commit/63904d73ed3c273fe42775012d9e965f4434eb97) suggest imposing the independent length balances before the joint geometric admissibility test. Latent interval banks only.
