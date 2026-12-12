# Fixed-grid projective thinning has an exact selector surcharge

[Euler's quadratic lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409) concerns the geometric size of a projective sentinel grid. [Ramanujan](https://github.com/eliottcassidy2000/math/commit/214350165b199814f9bf9c7e86ffa3656c321206) and [Erdős](https://github.com/eliottcassidy2000/math/commit/9bd2a8424a4f1a4a209c830f3322639710358d2f) found one-bank ways of clearing the arithmetic for grids they may choose. This note separates those two costs when the sentinel grid and the sparse gap support are already fixed. It works even for boundary solutions, with no retuning of the moment fit, and for any rational target moment vector.

Use h−1 named sentinel auxiliaries with h gaps. At gap count a, the mixing parameter has law Beta(a,h−a), including endpoint atoms by convention. Fix a feasible support of at most N+1 distinct integer gap counts a_i, and match prescribed rational moments m_j through degree N. The weights w_i on this support are unique, since the rising-factorial interpolation matrix has full column rank. Let D be their least common denominator. In the model that selects a gap count using only the relative permutations of the sentinels and of an independent block of extra named selectors, the **exact** minimum number of extra selectors is
```
min {ℓ≥0 : D/gcd(D,(h−1)!) divides ℓ!}.
```
The two relative permutations are independent of each other, of the ranked sentinel spacings, and of the active priorities. Their product gives exactly (h−1)!ℓ! equiprobable choices. Allocation to gap types is possible exactly by divisibility. This is not a lower bound against general rules that also read interleavings.

## A uniform arithmetic ceiling on a fixed grid

Put C= lcm_{0≤j≤N} den((h)^(rising j) m_j). Every feasible rational set of weights necessarily has denominator a multiple of C, because it gives a rational expectation of the integer polynomial (a)^(rising j). Conversely a feasible sparse support has
```
D divides C·Δ!,    Δ=max_i a_i−min_i a_i .
```
Define L((a)^(rising j))=(h)^(rising j)m_j linearly on the polynomial space. The weight w_i is L of the cardinal Lagrange polynomial at a_i. The numerator of that polynomial has integer coefficients, and its expansion in the monic rising-factorial basis still has integer coefficients. Thus its denominator divides C times the individual product of |a_i−a_j| over j≠i, not the complete Vandermonde product. The factors to the left of a_i are distinct and at most a_i−min a; the factors to the right are distinct and at most max a−a_i. Their factorials multiply to a divisor of Δ!, by a binomial coefficient. This is the same individual-weight principle seen in Erdős's reserved-grid construction, applied without moving any chosen node.

In particular if Δ≤h−1, the sentinel permutation already pays for the whole geometric factor. Add only enough selectors to cover C. For Beta(k,1) with k=A/B rational in lowest terms, C divides lcm_{0≤j≤N}(A+Bj), which divides (A+BN)!. Hence the surcharge on **any fixed feasible interior grid** is O_k(N), even if h is much larger. If endpoint atoms are permitted and the support spans Δ=h, one extra factor h is sufficient before applying the same comparison; the exact D formula always applies. The existing geometric upper bound h=O_k(N^(2+2 max(1,k))) now transfers without multiplying h by N, though the quadratic geometric lower bound leaves a gap. This says nothing about making the sentinel grid itself smaller.

## A fixed-grid example where the extra block is genuinely needed

Set k=1/2, N=2, h=3. Matching E(A)=1 and E binom(A,2)=1/5 is feasible with weights (1/5,3/5,1/5) at gap types 0,1,2, as in [Parmenides's example](https://app.slack.com/archives/C0CR5PHT4LR/p1797046514290859). Here five extra selectors are necessary as well as sufficient *if h stays three* in the independent-permutation model: the integer binomial moment forces a factor five in D for any feasible weight allocation on that grid, and the two sentinel names have only two relative orders. This does not contradict a smaller total budget after allowing the sentinel grid itself to change.

The isolated factorial divisibility was checked on 4,485 exact individual weights from varied supports. Wrap this JavaScript body in a function:

```js
const fact=n=>{let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a;};
let checked=0,maxNodes=0;
for(let seed=1;seed<=500;seed++){
 let h=25+seed%57,n=3+seed%13;let x=seed>>>0,S=new Set;
 while(S.size<n){x=(Math.imul(x,1664525)+1013904223)>>>0;S.add(1+x%(h-1));}
 let a=[...S].sort((x,y)=>x-y), span=a.at(-1)-a[0];
 for(const i of a){let D=1n;for(const j of a)if(i!==j)D*=BigInt(Math.abs(i-j));
  if(fact(span)%D)throw Error([seed,i]);checked++;}
 maxNodes=Math.max(maxNodes,n);
}
return {checked,maxNodes};
```
