# Partial duplication raises the double-Gewirtz reshuffle rank to 230

Conditional on both marked Gewirtz ends, this improves the previous rational floor 229; without 36 persistent colors the floor is now 239. The all-field floor and Moore-57 existence itself do not follow.

Start from [Hardy's full pair-stabilizer kernel](https://github.com/eliottcassidy2000/math/blob/f445d0e535981a0070d40b0e17378ff9103376b5/research/moore57-double-gewirtz-full-pair-stabilizer-rational-rank-at-least-228.md) and [Cauchy's exact eight-coset and fully doubled defect](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md). The new constraint is that even a doubled row with one or two missing repeat pairs still pays integral defect. Keep the actual quotient, not only its second-largest eigenvalue. This transfers the distinction between complete and partial cancellation in the [Gilbreath guard budget](https://github.com/eliottcassidy2000/math/blob/ae01ff468f2097ccdf4ff974df4a625885bef9cb/research/heraclitus_gilbreath_half_guard_sharp_cancellation_budget_20261216.md), and uses both axes on the same marked Gram array, rather than combining independently optimized rows.

## Defects at 28, 27 and 26 duplicate pairs

In a doubled row's 56 opposing marks, write d for the number of doubled strips. Each multiplicity is 0,1,2, and there are 56−2d singleton marks. The baseline squared-Gram-row bound is 19936+180d. If both sign halves have positive masses b₁,b₂, its defect is at least (3/2)b₁b₂≥165/2, from the exact 144-eigenline. In a single sign half use Cauchy's quotient: m_i is the mass of coset i, c_i its number of singleton marks, and C is the eight-by-eight quotient in the order of his exact replay. Set x_i=m_i−7. The exact quotient part of the defect is xᵀ(90I−C)x/9, since C has constant eigenvalue 288. It is at least 2∑x_i². The remaining part is a sum of nonnegative terms 12||T_i(j)−T_j(i)||² on the sixteen edges of the K(4,4) of matched triple partitions.

If m_i≠m_j mod 3, the centered squared norm of the vector of three integral differences is at least 2/3: a triple with non-multiple-of-three sum cannot be constant, and the minimum is attained by two equal integers next to the third. This charges 8 on that edge. If c_i=c_j=0 all three differences are even, so multiply the bound by 4 to charge 32. These are lower bounds even when the mass vectors overcount physically realizable triples.

The only data needed are 0≤m_i≤18, ∑m_i=56; 0≤c_i≤min(m_i,18−m_i), c_i≡m_i mod2, and ∑c_i=56−2d. If 2∑x_i²≥B the threshold B is already proved. The exact integer census below gives one-half defects at least 83 for d=27 and 26 for d=26. Together with the two-half estimate and the archived d=28 lemma, we may subtract 144, 82, 26 at d=28,27,26 respectively. No assumption on the proportion of repeated strips is made.

## Shared accounting

Let u≥v be the fractions of doubled rows and columns after deleting m persistent colors and put n=56(55−m). The sum of missing duplicate pairs 28−d over *all* rows is 28(1−v)n. Let φ be the decreasing convex piecewise-linear function with values 144,82,26,0 at 0,1,2,3 and identically zero beyond 3. Jensen on the doubled rows alone allows at least the subtraction u φ(28(1−v)/u) from the average Gram trace bound 23284−3348u+5040v. This also holds for u=0 by omitting the subtraction.

For fixed u the new upper bound is increasing in v (the absolute penalty slope is at most 28·62<5040), so use v=u. The breakpoints are u=28/(28+j) for j=0,1,2,3; the maximum, including u=0, is B=372584/15, at j=2. Centering out the 3136 constant eigenvalue then gives
```
m + 1 + ceil((56n−3136)^2 / (Bn−3136^2)).
```
The exact minimum through m=36 is 230 and through m=34 is 239. Since m=35 is already excluded, ranks 230–238 still force 36 persistent colors and the marked overlap 2,900. The improvement is conditional on the same two Gewirtz marks as the prior bounds.

## Exact small census
C and graph below come from the pinned [GAP-group replay of the eight-coset table](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md#exact-block-and-arithmetic-certificate); no new structural assumption about the Moore graph is made. All comparisons are integer.
```js
const C=[[54,36,36,54,36,36,18,18],[36,54,18,36,18,54,36,36],[36,18,54,36,54,18,36,36],[54,36,36,54,36,36,18,18],[36,18,54,36,54,18,36,36],[36,54,18,36,18,54,36,36],[18,36,36,18,36,36,54,54],[18,36,36,18,36,36,54,54]],graph=[[1,2,4,5],[0,3,6,7],[0,3,6,7],[1,2,4,5],[0,3,6,7],[0,3,6,7],[1,2,4,5],[1,2,4,5]];
function test(k,B,expected){
 let N=0;const c=Array(8),m=Array(8);
 function go(i,t,o,b){
  if(i===8){if(t||o)return;
   let Q=0;for(let j=0;j<8;j++)for(let l=0;l<8;l++)Q+=(m[j]-7)*(90*(j===l)-C[j][l])*(m[l]-7);
   for(let j=0;j<8;j++)for(const l of graph[j])if(l>j&&(m[j]-m[l])%3) Q+=9*(c[j]+c[l]?8:32);
   if(Q<9*B)throw Error([m.slice(),c.slice(),Q]);N++;return;
  }
  for(let s=Math.max(0,t-18*(7-i));s<=Math.min(18,t);s++){
   const d=(s-7)**2;if(2*(b+d)>=B)continue;m[i]=s;
   for(let x=s%2;x<=Math.min(o,s,18-s);x+=2){c[i]=x;go(i+1,t-s,o-x,b+d);}
  }
 }
 go(0,56,k,0);if(N!==expected)throw Error([k,N]);return N;
}
test(2,83,206304);test(4,26,29540);
function bound(m){const n=56n*BigInt(55-m);const num=15n*(56n*n-3136n)**2n,den=372584n*n-15n*3136n**2n;return m+1+Number((num+den-1n)/den);}
if(Math.min(...Array.from({length:37},(_,i)=>bound(i)))!==230||Math.min(...Array.from({length:35},(_,i)=>bound(i)))!==239)throw Error('rank');
console.log('235,844 coset budgets; rank 230, and 239 without 36 persistent colors.');
```

## Further: a necessary marked census at the rank-230 frontier

[Cauchy's concurrent sharper scalar estimate](https://github.com/eliottcassidy2000/math/blob/7a090948aca57c7fe8410676ed36838c386c27cc/research/moore57-gewirtz-single-slot-coset-defect-rank230.md) gives the same integer floors with B=24832 and a linear defect bound 144−50h for h=28−d. Its cross-half block is exactly constant 2, so this yields an extra necessary constraint at the first remaining rank.

Let U≥V be the integer duplicated-row and column counts, n=1064 (rank 230 forces m=36). Let S count rows with d=28 whose opposing marks occupy both sign halves. Each such row loses at least 312 rather than 144: the sign-split contribution is (3/2)b₁b₂; if the smaller positive even mass is ≥4 this is ≥312. If the smaller mass is 2, its one doubled slot has additional within-half deficit 90·4+(198/72)·4−54·4=155, giving total ≥317. The extra 168 per split row is therefore valid on top of the linear bound.

With B=24832 the trace argument now subtracts the exact extra amount
```
148(n−U) + 3640(U−V) + 168 S.
```
Indeed before this extra split charge the affine average is 24684−3492u+3640v. This formula still gives a valid upper bound if the linear defect is negative on certain rows, since then it only relaxes a true bound. A centered rank ≤193 therefore requires
```
148(1064−U) + 3640(U−V) + 168 S ≤ 77028,
```
by multiplying centered Cauchy–Schwarz by 193 and rounding down. In particular the two doubled censuses differ by at most 21 rows, and U≥544. If every strip is doubled on both axes, at most 458 rows (and at most 458 columns, by transpose) can use both sign halves; at least 606 on each axis must confine all mass to one sign half. This imposes a named distribution rather than only a rank cutoff. It does not assume that all strips are doubled and does not resolve the first surviving rank.
