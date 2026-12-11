# Two cancellations in the sparse Syracuse primitive energy

Refine the [fixed-delay carry counts](https://github.com/eliottcassidy2000/math/blob/68bb3ee6cbbf0205b5eb485821e38933229b5a2f/05-knowledge/results/riemann_syracuse_carry_rational_counts_universal_first_energy_correction_20261211.md) using the shared-singleton deletion also used by [Gauss](https://github.com/eliottcassidy2000/math/blob/148ed62c277bbead134efdd922473fb4a1634ed9/05-knowledge/results/gauss_syracuse_alias_two_guard_layers_20261211.md). For any fixed number d≥4 of extra delays and k positions, M=binom(k+d−1,d), the uniform primitive squared energy is
```
M^(-1) [1 − d/k + d(d−1)(d−2)/k³ + O_d(k^(-4))].
```
The k^(-2) term vanishes for d≥3. The d=2 and d=3 low seams should not be extrapolated from the third-order coefficient.

## Finite reduction for arbitrary d

Use the carry graph (i,j,v) from the preceding note. Delete zero-carry idles; a length-l path with s zero vertices, including its first vertex, contributes z^l/(1−z)^s. Retain only paths that do not represent equal words. For the three highest possible poles it suffices to consider s≥d−2.

Also delete every transition spending (1,1) from a zero carry with equal used counts. Such a transition is from zero to zero, consuming one on either side. The remaining transitions still work: deletion decrements the budget and the subsequent used counts by one on both sides, and divides all earlier scaled contributions and carries by two. Those earlier carries are divisible by two, since before the deletion each summand's ordinal still has at least one unit of unused budget on both sides, and the carry recurrence only divides by odd 3. Reversing the deletion inserts a matched step at any zero vertex with equal used counts. If a reduced core has u such vertices and reduced budget h, there are binom(d−h+u−1,u−1) ways to insert d−h deleted singletons. This includes repetitions of insertion at a single core vertex. Each insertion increases both the length and the zero-vertex count by one. A terminal accepted full pair is unchanged by this operation, and a pair is diagonal exactly when all scanned spending pairs agree (at coarser precision the remaining spending is forced).

To bound h, between adjacent zero vertices a nonempty segment must spend at least one delay on each side, as the rational sum of terms of one sign cannot be zero. A segment spending exactly one on each side must occur at equal used counts and at the same site: equality of two binary multiples of powers of 3/2 first fixes the power by the 3-adic valuation, then fixes the binary weight. This is precisely the deleted move. Thus at most six nontrivial completed segments survive: relative to the at least d−3 complete segments, each side can spend at most three extra delays including its uncompleted tail or unspent delays. In the reduced path, h equals the number of its completed segments plus that same leftover budget, hence h≤9. This makes the computation independent of the original d.

## Reduced census and pole coefficients

The following six columns are h, pole deficit e=h+1−s, reduced length l, insertion places u, indicator a for full spending on both sides, and multiplicity. A core is counted in the off-diagonal part of B always, and in A if a=1. A refers to full precision k, and B to one-coarser precision k−1.
```
2 2 1 1 0 2
2 1 2 1 0 2
3 3 1 1 0 4
3 2 2 1 0 4
3 2 3 1 0 2
3 3 2 1 0 2
4 3 2 1 0 6
4 3 3 1 0 8
4 3 4 1 0 2
4 3 4 1 1 2
4 3 2 2 0 2
4 2 3 2 0 2
5 3 3 2 0 6
5 3 4 2 0 2
6 3 4 3 0 2
```
To replay the finite census, count all prefixes of the stripped carry graph with h≤9:
```js
let table=new Map();
for(let h=1;h<=9;h++){
 function go(i,j,v,s,l,distinct,u){
  if(s+Math.min(h-i,h-j)+(v?1:0)<h-2)return;
  if(distinct&&s>=h-2){
   const key=[h,h+1-s,l,u,+(i===h&&j===h)].join();
   table.set(key,(table.get(key)||0)+1);
  }
  for(let i2=i;i2<=h;i2++)for(let j2=j;j2<=h;j2++){
   const a=i2-i,b=j2-j;
   if(!v&&(!a&&!b||i===j&&a===1&&b===1))continue;
   const t=v+2**(h-i)-2**(h-i2)-2**(h-j)+2**(h-j2);
   if(t%3)continue;
   const w=2*t/3;
   go(i2,j2,w,s+(!w),l+1,distinct||a!==b,u+(!w&&i2===j2));
  }
 }
 go(0,0,0,1,0,false,1);
}
console.log([...table]);
```
The pruning bound allows one return without spending on both sides if the current carry is nonzero; after that, every complete segment spends on both sides. The acyclicity after idle removal follows by increasing i+j or decreasing the absolute nonzero carry.

After restoring the deleted singletons, for d≥4 the e=1 row gives 2z^d in the numerator over (1−z)^d; the e=2 rows give (1−z)(2d z^(d−1)+2z^d). The e=3 rows evaluated at z=1 give (1−z)^2(d²+d+6) to the order needed. In detail their multiplicities sum to 24+2(d−3)+8(d−4)+(d−4)(d−5); absent h=5 or h=6 rows give zero at the smaller eligible d. Expanding in w=1−z, the top terms of the B numerator are 2+2w+6w². The A numerator at the same denominator starts at 2w², from the unique full-spending row. Terms of lower pole order contribute O_d(k^(d−4)) to the counts.

In 3A(k)−B(k−1) the leading w² contributions cancel to this accuracy: both supply 6 times a leading binomial of degree d−3, with just a one-index shift. The primitive energy relative to M^(-1) is therefore
```
1 − d/(k+d−1) − d(d−1)/[(k+d−1)(k+d−2)] + O_d(k^(-4)).
```
The two fractions cancel at order k^(-2), and expanding one order further gives the stated third term. The same e=1,2 evaluation holds at d=3 and proves its second-order cancellation irrespective of the third term. These are fixed-budget Fourier laws, not claims about ordinary Collatz orbit behavior.
