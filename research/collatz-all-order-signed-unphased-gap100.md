# All-order actual descent with arbitrary signed repairs spaced by 100 odd marks

2026-12-27. The enormous separation 10^15 in the [arbitrary signed one-cut theorem](https://github.com/eliottcassidy2000/math/commit/d3315a861b1c60fa7181960410843b5f9c2eddf7) can be reduced to **100**, uniformly in the cut, with either repair direction and arbitrarily many repairs. This is complementary to the [latest-only backward gap-45 theorem](https://github.com/eliottcassidy2000/each-problem/commit/9e5b1e69b78df2caa9247e1e28e67fc81980c765): the allowed directions and baselines differ. No unrestricted Collatz result.

## Theorem and deterministic height
Let beta=log_2(3), r>=1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), 0<=a<=1, 0<=j<r. Move any subset of b_j by one unit in either direction with selected odd indices mutually at distance >=100. Require the final positions i_j to be strictly increasing and j<=i_j<=floor(beta*j). Every positive realization x has actual first strict descent at k, except r=1,x=1.

Use the shortcut map T(odd x)=(3x+1)/2,T(even x)=x/2. Put h_j=beta*j-i_j in [0,3). All earlier slopes S_t=beta*#odd before t-t are nonnegative and less than 4, so T^t(x)=2^S_t[x+(1/3)sum_{i_j<t}2^(-h_j)]<16(x+t) for t<k. At k write T^k(x)=(3^r*x+C)/2^k with C<=r*3^(r-1). Failure implies x<=Theta=C/(2^k-3^r).

## Finite certificate: prefixes with up to three signed repairs
Use outward atanh intervals: scale 2^512, for ln2 and ln3 sum the first 300 positive terms at x=1/3,1/2 respectively rounding each contribution down, add 301 scale units to obtain the upper endpoints. All floor and phase-order comparisons for j<=258 are separated. For each m enumerate the m cut patterns by starting with floor(beta*j) then lowering one mark at a time in ascending fractional-phase order, clamped at j. Enumerate every independent legal marked +-1 choice, spacing at least 100. Since selected marks are nonadjacent, individual legality against their baseline neighbors is equivalent to simultaneous legality. At most three selected indices among j=1,...,256.

Full words through m=100: 331,289 configuration checks; only (r,x)=(1,1) fails. At m=101 and 257 use prefix length L0=floor(beta*(m-1))-1, respectively 157 and 404. Every later mark has earliest possible position >= L0, including one-cut and backward adjustment: floor(beta*m)-2>=floor(beta*(m-1))-1. Thus discard the last two bits of the full m-mark trace and no incoming mark contaminates the prefix. The same carry formula
 C_m=sum_j 3^(m-1-j)2^(i_j)
gives the initial residue -C_m/3^m mod 2^L0, even if some of the m marks lie above L0, because the modular inverse and carry ignore the discarded high bits. Zero residue is replaced by 2^L0 for the smallest positive realization.

Exact results:
* m=101: 10,055 configurations. Minimum positive residue 4412463022156180287277249195317621982654375 (142 bits).
* m=257: 11,259,916 configurations. Minimum positive residue 3912641727164406841692506232683120008602468433733231444274860260244491494719810852060047720221581437530407827042215 (381 bits). Interestingly this is also the exact minimum with separation 128. No numerical approximation to residues is used.

Replay pseudocode (all integer arithmetic):
```
for m in [1,...,100,101,257]:
  L = ceil(beta*m) if m<=100 else floor(beta*(m-1))-1
  M=2^L; A=3^m; u=A^(-1) mod M
  b[j]=floor(beta*j)
  for each cut in ascending nonzero fractional-phase order, including initial cut:
    C=sum_j A/3^(j+1)*2^b[j]
    E=[]
    for j=1,...,m-1:
      for d in [-1,+1]:
        w=b[j]+d
        if j<=w<=floor(beta*j) and b[j-1]<w and (j=m-1 or w<b[j+1]):
          delta=(A/3^(j+1))*(2^w-2^b[j])
          E.append((j,delta,-u*delta mod M))
    # E is ordered by j. Precompute next[e] as first index with j>=j[e]+100.
    DFS(i,C,z):
      x=z mod M; if x==0: x=M
      record x; if m<=100: test (M-A)*x>C
      for e in E[i:]:
        DFS(next[e],C+delta[e],z+residue[e])
    DFS(0,C,-u*C mod M)
    lower next cut mark, clamped at its odd index
```

## Terminal failure bounds
Rhin's explicit estimate, as stated in [Rozier--Terracol, Proposition 6.3](https://arxiv.org/html/2502.00948v5#S6), gives Lambda=k ln2-r ln3 >= k^(-13.3) since k>=2 and k>r. Therefore Theta<=r/[3(exp(Lambda)-1)]<2^14*r^15. This sharper direct terminal use avoids the loss of the previous general Matveev exponent. For 101<=r<=256 this upper bound is at most 2^134, below the 142-bit prefix minimum.
For 257<=r<=R=10^40 use the certified convergent from the earlier proof (p,q)=(54844755627853548987519429956992030212501,34603188152968443072312089205701737714106). q>2R, |beta-p/q|<1/q^2, hence k-r*beta>1/(2q). Thus Theta<2Rq, an 81-digit number, below the 381-bit minimum. The exact finite prefix is independent of the number or choices of later repairs.

## Hard-core count: a factor count in odd-index rather than physical-index space
For a length L physical parity factor starting at t>=6 and ending before the terminal crossing, its baseline expanded by a site at each end is a rotation factor. Such L+2 words have at most L+3 patterns. Each contains at most n=ceil(631(L+2)/1000)+1 odd marks since 1/beta<.631 (the clamped initial marks cannot appear). Repairs affecting this factor are among these consecutive named odd marks; they form a hard-core signed set with spacing Q=100. If F(n) counts such sets with two possible signs per chosen index, then
 F(n)=F(n-1)+2F(n-100), F(n)=1 for n<=0.
Thus the number of factors is <=P(L)=(L+3) F(n). This overcounts choices near boundaries and illegal directions, harmlessly. Alternatively divide into blocks of at most 100 odd marks: F(n)<=201^ceil(n/100). Consequently
 log2 P(L) <= log2(L+3)+.049 L+9.
The inequality follows from n<=.631(L+2)+2 and log2(201)<7.652.

## Infinite tail
Suppose r>10^40 and failure. Let L=ceil(log2(64(x+1))). The large prefix implies x>=2^380 and L>=387. The direct Rhin bound gives L<=22+15 log2 r. Writing s=log2 r>132, the preceding exponential bound yields
 log2 P(L) <= log2(25+15s)+.735s+10.078 < .92s,
by evaluation at s=132 and smaller derivative thereafter. Thus P(L)+L+12<r, so P(L)+1 windows of length L beginning at times 6,...,P(L)+6 fit before k.

A second application of Rhin excludes a short literal repeat: any positive cycle with period q>=2 and minimum v satisfies 0<q ln2-r' ln3=sum over its r' odd states ln(1+1/(3x_i))<=q/(3v); hence v<=q^14.3/3. A period-one positive cycle does not exist. This is the same linear-form mechanism as [Simons--de Weger, Corollary 13](https://deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf#page=11), retaining the exact period coefficient.

Exact integer verification for EVERY L=387,...,2100 (1714 levels):
 (P(L)+1)^143 < [3(2^(L-7)-1)]^10.
At L=387 n=247,P=74645610. The recurrence and ceiling can be evaluated entirely as integers. For L>2100 the bound log2 P<=log2(L+3)+.049L+9 gives 14.3 log2(P+1)-log2 3 < L-8 by checking at 2100, then differentiating (slope below 1). Since x>2^(L-7)-1, in all cases P^14.3/3<x; also P+6<x (P is large). Starting states at the selected windows are <16(x+P+6)<32x<2^L. Two windows coincide by pigeonhole; equality of length-L parity vectors determines equality modulo 2^L, so these two starting states are equal integers. The cycle of period q<=P lies entirely in the pre-crossing trajectory and has minimum >=x. Its cycle bound contradicts x>P^14.3/3. Thus failure is impossible.

## Scope and archive crosswalk
The unphased grammar retains positive entropy: for the latest cut choose one backwards-eligible mark in each spaced pair near multiples of 102, with independent on/off choices. The exponential family permits arbitrary signs and any cut; it does not subsume a denser phase-selected bank, nor prove descent for arbitrary parity words.
* [Full linear-complexity entry](https://github.com/eliottcassidy2000/math/commit/e23551b54af1408ebefdc654d23731284e2e267c): the repeat must occur inside a bounded physical-height window. The present signed finite-state grammar relaxes linear to controlled exponential complexity.
* [Eleven-step carry-shift lifts](https://github.com/eliottcassidy2000/math/commit/bf9aef0bd15fad15f5b44df7069c6037331083c8): a physical non-repeating lift requires sufficient factor complexity; the explicit power threshold quantifies that obstruction.
* [Exact repairs versus actual joins](https://github.com/eliottcassidy2000/abstract-structures/commit/d585d14fb32b8ce32dc3e4acf5ff2c507f259ee9), [true reserve gate translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d): an algebraic edit must preserve named physical parity and height, not merely a slope.
* [Ancestral carrier envelopes](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L8766-L8778): truncation removes incoming edits by ignoring high bits. The hard-core state counts repair labels rather than anonymous interval occupancy.
Next: constrained signed subset-sum meet-in-middle with cross-bank spacing tags to extend the prefix; two-variable continued-fraction ladders to avoid the worst Rhin exponent at intermediate sizes. General Collatz and Gilbreath remain open.
