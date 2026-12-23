# At triangular budget five: complete optimal clock grammar and rank-one cyclic count

Cycle 148/223, 000081 opening title only, independent combinatorics. The [all-budget bulk theorem](https://github.com/eliottcassidy2000/math/commit/2155792b8cc0806d8023921e45e96ba648766c09) gives minimum mean 2 when o=5, since o+1=T_3. We now classify EVERY clock attaining it, including the hidden nonbinary branch and its exact cyclic entropy.

Let k be periodic nonnegative integer digits with k_(i+1)<=k_i+1 and F_t=sum_(d>=0)(k_(t+d)+1-d)_+>=6 everywhere. At mean2, the complete language is either the constant 2 word or a cyclic concatenation of blocks
    A=123, B=1223, C=1232, D=12232,
with C,D followed only by A,C. All other transitions allowed.

Proof of range, without a state census: choose a maximum centered cumulative-sum cut t. All prefixes of k-2 have nonpositive sum. Thus F_t<=max_L [3L-L(L-1)/2]=6, with equality possible only L=3 or4. As F_t>=6, a prefix of length3 or4 returns to the same centered maximum. Enumerate these short prefixes of mean2 with k_(i+1)<=k_i+1 and all centered prefixes nonpositive. Length3: 123,222. Length4: 1223,1232,2123,2222. In particular no 0 or digit above3. Repeat from the next maximum cut, covering every subsequent digit and hence the whole periodic word.

If a 1 occurs, F>=6 forces it to be followed by 23 or 223 (next digit<=2; a next 1 would make F<=5). Thus each 1 has a distinct 3 ahead of it, with only 2s between them. Since mean2 says equal numbers of 1 and3, no unmatched 3 exists. If no 1, the word is constant2. Every nonconstant word therefore decomposes uniquely at its 1s into 1 2^a 3 2^b, a=1 or2. If b>=2, the second-last 2 before the next 1 has F=3+2=5, impossible. If b=1, the last 2 before the next 1 has F>=6 exactly when that next 1 starts 123, not 1223. This gives the asserted transitions. Conversely check the four kinds of position: at 1 the forced block gives F>=6; a 2 before3 gives 3+3>=6 (or 3+2+2 if two before); a 3 gives at least 4+1+1 or4+2; a 2 after3 with b1 gives 3+1+1+1 by the following a1 rule. Every block is balanced at mean2. This proves sufficiency.

## Exact count on n named sites
A block start carries a in {1,2}; b=0 allowed for either next a, b=1 only if next a=1. Weight by block length with variable z. The two-state transfer is
    T(z)=[[z^3+z^4,z^3],[z^4+z^5,z^4]].
Surprise: its second row is z times the first. Therefore tr(T^m)=(z^3+2z^4)^m, despite the genuine length-five D and forbidden seams. For n named circular digit sites, m block starts, the count is n/m times the number of ordered m-block cyclic compositions with length n (choose one of n named positions as first start, divide by the m actual starts). Add the single constant word. Exact number is
    1 + sum_(m>=1, 0<=n-3m<=m) (n/m) C(m,n-3m) 2^(n-3m).
Equivalently nonconstant named counts are coefficient of (3z^3+8z^4)/(1-z^3-2z^4). Their positive entropy is log of the real root lambda>1 of lambda^4=lambda+2; gcd(3,4)=1 gives unique dominant pole. The period spectrum includes every sum of 3s and 4s, but these are counts at period dividing n, not exact least periods (which can be recovered by Mobius inversion).

Independent exact checks: full enumeration over digits1..3 at n<=12 matches:
1:1, 2:1, 3:4, 4:9, 5:1, 6:4, 7:15, 8:17, 9:4, 10:21, 11:45, 12:36.
A separate bounded-state calculation on all 7776 states of the o5 compiler found 3881 bulk edges, 1294 zero-slack edges for shifted cost k-2, potential minimum -3, and exactly a constant self-loop plus the 15-state recurrent nonconstant component (four transient exits lead to the constant word). The elementary proof above does not need that matrix.

Archive roots: [THM-5202 rank-one Moon-Busch ribbon bottleneck](https://github.com/eliottcassidy2000/math/commit/070f92eda017b994412258e7ea194ccd00c49e86), [uniform-return tribonacci transfer](https://github.com/eliottcassidy2000/math/commit/5e318b87f94330640f6bc694e6b7179b784f587d), [square-sum forced-seam cyclic transfer](https://github.com/eliottcassidy2000/math/commit/7449b02ff388058a3ed5f4c19c53465b32e4bf2c). Here rank-one collapse retains total counts while forgetting a genuine forbidden marked seam; exact bridge to the project's interest in recursive triples and tetrahedral completion. This classifies bulk clocks, not actual finite physical optimal margins at o=5, and not Chan-Pak itself.
