# All-threshold block-collision distribution, critical moment and rare maximizing starts

2026-12-22. Extension of [Heraclitus's sharp maximum for the #367/#935 block conversion](https://github.com/eliottcassidy2000/math/blob/7410769d1ffed25e42a31a674cfb61ebe62e1260/research/heraclitus-erdos367-935-all-threshold-sharp-block-collision-factorial-law.md).

Let B_j retain prime powers of exponent >=j, and define
R_j(n)=B_j(prod_{i=0}^{k-1}(n+i))/prod_i B_j(n+i).
Take n uniformly over the exact period prod_{p<k}p^j (or natural density at fixed j). All local factors R_{p,j}=p^E are independent by CRT.

For p<k put L=ceil(log_p k), s_i=v_p(i!(k-1-i)!), S=max_i s_i=v_p((k-1)!), and suppose j>=L+S+1. Then the full nontrivial local distribution is:
- for every marked slot i with s_i>0, E=s_i occurs with probability p^-j;
- for each h=1,...,s_i, E=j-h+s_i occurs with probability (p-1)p^(h-1-j);
- add these contributions for all slots with coincident exponents; all other mass at E=0.

Consequences:
1. P(R_{p,j}>1)=p^-j sum_{i:s_i>0} p^s_i.
2. **E[R_{p,j}]=1+(1-1/p) sum_i s_i p^s_i**, constant IN j, once above threshold.
3. For every real theta>0, E[R_{p,j}^theta] tends to 1 for theta<1, is the displayed nontrivial constant at theta=1, and grows asymptotically like A_{p,k,theta} p^((theta-1)j) if theta>1, with A=(p-1)/p sum_i sum_{h=1}^{s_i} p^(theta*s_i+(1-theta)*h). For fixed k>=3 the global moment is the product of these. Thus rare collisions carry a non-vanishing amount of mean; for theta>1 the exponential base is the prime primorial below k.
4. Maximum E=j-1+S occurs at exactly (p-1) prod_{digits d of k-1 in base p}(d+1) residues mod p^j. Hence the exact global natural density of sharp-maximizing starts is the product of these counts divided by prod p^j. This sharper matching property is a Lucas-digit no-carry census, not just a CRT existence statement.

Global stable mean examples: k=3 ->3; k=4 ->25; k=5 ->279. The mean remains bounded while the supremum tends to infinity and the density of any discrepancy tends to zero. No unconditional solution of either Erdős problem is claimed.

## Proof
If x=n+i has maximal p-valuation v in a block, every other term's valuation is at most that of its difference from x: v_p(n+l)<=min(v,v_p(l-i)) when the two valuations differ, and <=v_p(l-i) also when equal. Thus the total valuation is at most v+s_i. If the block reaches threshold j, v>=j-s_i>=L+1. There is exactly one such high term because each difference has magnitude <k<=p^L. Every other term now has valuation EXACTLY v_p(l-i), hence total other valuation s_i, each individually below j. If v>=j the large valuation cancels in the ratio and E=s_i. If v<j the ratio is zero-exponent unless v+s_i>=j, and otherwise E=v+s_i. The high-slot events are disjoint. Counting residues at v>=j, or v=j-h for 1<=h<=s_i, gives the distribution.

For the mean: contribution from the high slot to E[R]-1 is
p^-j*(p^s-1) + sum_{h=1}^s (p-1)p^(h-1-j)(p^(j-h+s)-1).
The subtracted tail is p^-j*(p^s-1), canceling the first term exactly. The remainder is (p-1)s p^(s-1). Raising R to theta gives the stated moment law by the same finite sum and taking j large. Independence is exact because R_{p,j} uses only n mod p^j. The maximizing exponent requires s_i=S and h=1 (the high branch E=s_i cannot maximize). Since s_i=S-v_p(binomial(k-1,i)), Lucas's theorem says that precisely the digitwise submasks i of k-1 attain it. Each high slot with v=j-1 has p-1 residues.

## Replay
47 complete residue histograms over p=2,3,5,7, k<=16, j=L+S+1, with p^j<=200000, were enumerated and matched exactly with the predicted full distribution. The main proof requires no replay.

## Three historic mechanisms
- [March central factorial master-polynomial experiment](https://github.com/eliottcassidy2000/math/commit/78f6558a2e28f92713d2bdb1ead76adbadcebcea): the free-position factorial hierarchy motivates retaining i!*(k-1-i)! instead of only the aggregate factorial. The historical W-polynomial hypothesis was an experiment; no identity with the block ratio is claimed.
- [July trinomial Newton-polygon Kummer carry reframe](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968): valuations via carry counts make the precise Lucas digit support of maximizers natural.
- [June LRC14 Mordell–Tornheim uniform tail constant](https://github.com/eliottcassidy2000/math/commit/d352dc4f0014e98da072066d52dc36c7b894fb50): pricing the entire tail can give a fixed exact constant instead of an increasing worst case. Here a literal rare-event moment identity gives the fixed mean, not a bound on every start.
