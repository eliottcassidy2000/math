# Non-star comparison degree is at most 336

Conditional on Moore-57 and its maximum 400-point cocliques. [Littlewood's line completion](https://github.com/eliottcassidy2000/math/blob/b9ab9835b7cdedefc6345073b67467a96c7e6025/research/littlewood-moore-one-deficient-line-degree-gap-342.md) gives degree 400 or at most 342. We exclude the next six degrees, 337 through 342.

Let d=400−m be missing switching planes. Write a_p for the point deficit from 57 and b_l for the line deficit from eight. Use [Weil's line identities](https://github.com/eliottcassidy2000/math/blob/782e12af5a5a9c6e7bde09882e1749cd4a4b4410/research/weil-moore-switching-degree-391-forces-d9-root-completion.md) or derive them from the [incidence Gram identity K²=49K+8aaᵀ](https://github.com/eliottcassidy2000/math/blob/9980448ce2fcc0ee6af3f77807c8dcaa5c9a9df6/research/hardy-moore-switching-degree-eight-gap.md), with K_pp=a_p and K_pq=b_(pq). In detail, every listed plane meets a line in one or eight points, so the point-deficit sum on a line is d+7b_l. The row sum and diagonal squared norm of K give Σ_(l∋p)b_l=8a_p and Σ_(l∋p)b_l²=49a_p/7+a_p²=7a_p+a_p². Hence
```
Σ_(l∋p) b_l(b_l−2) = a_p(a_p−9),
Σ_l b_l = 57d,   E := Σ_l b_l(b_l−2) = d(d−58).
```
No b_l equals one by Littlewood, so all a are zero or at least nine. A zero point can occur only on b=0 lines (its K row is zero). Any point with a=10 is impossible: its local excess 10 cannot be formed from the positive values 3,8,15,24,35,48.

At d=58 all lines have b=0 or 2, and all points have a=0 or 9. There are b=0 lines, but their point sum 58 is not divisible by nine. For d=59, there are b=2 lines since their number is at least (57d−E)/2, using b≤b(b−2) for b≥3. Each such line has eight positive points and sum 73, requiring an a=10 point. Impossible.

At d=60 each b=2 line has point sum 74 and must have exactly one a=11. Its local excess 22 forces two b=3 and two b=4 lines and thus 37 lines of b=2. There are at least 1,650 b=2 lines, requiring at least 45 a=11 points; the total point excess 8E=960 permits at most 43. At d=61 each b=2 line instead has exactly one a=12. A point with a=12 has at most 40 b=2 lines (local excess 36 requires at least 16 of the total incidence weight on lines of b≥3; see replay). At least 1,647 b=2 lines require at least 42 such points, whereas total point excess 1,464 permits at most 40.

## Charge the higher line types at d=62 and 63

Set s=d−58, let u_p=count of b=2 lines through p, and let V_p=Σ_(l∋p,b_l≥3) b_l(b_l−3). On a b=2 line the sum of a_p−9 equals s, and each positive contributor has 10≤a≤9+s. Put x(a)=a−9 in this range and x(a)=0 outside it. Then
```
s n_2 = Σ_p u_p x(a_p),
16 n_2 = 8(57d−E)+Σ_p V_p.
```
Here n_2 counts lines, not points. Subtract to get
```
(57d−E)/2 = Σ_p [u_p x(a_p)/s − V_p/16].
```
For d=62 the ratio of each summand to its positive point excess a(a−9) is at most 9/11 (strict outside a=11), so the right side is at most (9/11)·1984<1643, the required left side. For d=63 the ratio is at most 13/20, and (13/20)·2520=1638 is exactly the required left side. Equality permits positive excess only at a=11 or 14; equality profiles there have respectively 37 and 49 incident b=2 lines. No b=2 line of point surplus five can now carry an a=11 point: surplus two cannot combine with further surpluses two or five to give five. Thus all positive excess is at a=14. There are 36 such points and the sum Σa=3591 gives 343 points of a=9, so 21 points have a=0. A line through a zero point and an a=14 point would have b=0 and point sum 63, but 9x+14y=63 with x+y≤8 forces y=0. Contradiction.

The tiny local replay below computes the ratio numerator after multiplying the summand by 16s; it enumerates every possible count of incident b=3,...,8 using the local excess. Other a values have x=0 and make nonpositive contributions.
```js
function maxNumerator(a,s) {
  let best=-Infinity;
  function f(b,rem,mass,pen) {
    if (!rem) {
      if (mass<=8*a && mass%2===0)
        best=Math.max(best,16*((8*a-mass)/2)*(a-9)-s*pen);
      return;
    }
    if (b>8) return;
    for(let j=0;j*b*(b-2)<=rem;j++)
      f(b+1,rem-j*b*(b-2),mass+j*b,pen+j*b*(b-3));
  }
  f(3,a*(a-9),0,0);
  return best;
}
for (const [s,want] of [[4,[1152,1840,2560]],[5,[1144,1820,2528,3640]]])
  for(let i=0;i<want.length;i++)
    if(maxNumerator(11+i,s)!==want[i]) throw Error('profile');
if(maxNumerator(10,4)!==-Infinity || maxNumerator(12,3)!==1860) throw Error('basic profile');
```
At a=12 direct enumeration gives least admissible mass 16, attained by two b=3 and two b=5 lines. At a=14 and s=5 the unique maximizing profile has two b=7 lines. These assertions follow by the same recursion and can also be checked among the six small coin values.

Together with the prior [degree-400 star classification](https://github.com/eliottcassidy2000/math/blob/b06bb75fd43ec81757fc05b8e702c98d78cbd7a1/research/hardy-moore-projective-coclique-component-star.md), the comparison degree is 400 or at most 336. This does not exclude 336 or establish existence of the ambient graph.
