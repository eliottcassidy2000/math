# A first late Hofstadter Q return forces a nearly full-scale two-step crash

Use the ordinary Hofstadter recurrence on a legal prefix. Fix h between 6 and 41; let T be the last occurrence at most h in the checked prefix through 512. Suppose n>T is the first later index with Q(n)≤h (so n≥513). Put u=Q(n−3). **A value within a bounded distance of n occurs in one of rows n−4,n−5 and drops to bounded u at n−3; the very next row jumps back to within a bounded distance of n.** In particular a late return below eight forces a drop of at least n−17 within two steps before the actual return, and the jump immediately following that dip is at least n−17. At threshold ten the corresponding crash bound is n−27 (and the immediate rebound is at least n−27). This describes a near-diagonal, low, near-diagonal event strictly before the final low output; it does not rule out a first late return.

The transfer is from [Littlewood's shifted near-diagonal read](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192) and complements [Euclid's rebound linear in n](https://github.com/eliottcassidy2000/math/commit/177034324de26f8cc319ff1db261696d18551213): Euclid's earlier rebound may be much farther back; the downward variation here is confined to the two marked predecessor rows. See also [Weil's exact first-six stencil](https://github.com/eliottcassidy2000/math/commit/ba7b66a1956b1cf9fe2dd9e6182a4fad3fda3eb0) and the [ordinary recurrence](https://arxiv.org/abs/chao-dyn/9803012).

## Address pivot

Let (a,b) be the final ordered parents with b≥2, and set V(a,b)=a+Q(b−1)−1. Firstness puts a,b≤T. The shifted rows give u≤V: at j=n−2−u, Q(j+1)=n−a−Q(b−1), and Q(j+1)≤j+1 by legality of the next row. The finite prefix gives V(a,b)≤U_h≤2h+1 for all h=6,…,41. Write the parents of u in order as c=n−3−Q(n−4) and d=n−3−Q(n−5). Both cannot be late, since each would contribute at least h+1, exceeding U_h.

* If c≤T, the single downward difference Q(n−4)−Q(n−3) is n−3−c−u≥n−A_h, where A_h=3+T+U_h.
* If c>T, then Q(c)≥h+1, so Q(d)≤V(a,b)−h−1 and d≤T. Let m_h(v) be the last index through T with Q≤v, or zero if there is none. Then the net downward difference Q(n−5)−Q(n−3) is at least n−B_h, where B_h=max(3+V(a,b)+m_h(V(a,b)−h−1)) over pairs with m_h≥2. In this branch one of those two steps falls by at least ceil((n−B_h)/2).
* The next-row rebound is exactly Q(n−2)−u=n−b−u, at least n−C_h with C_h=max(b+V(a,b)) over eligible pairs.

For h=8…15 the [two-sided test](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192) already excludes c≤T. At h=16 the exceptional early pair c=30,u=17 gives the exact single drop n−50, so the net two-step-or-shorter bound is n−50 in that case. Here are some constants (the replay outputs the complete range):

| h | T | U | A: one step if early | B: two steps otherwise | C: next rebound |
|---:|---:|---:|---:|---:|---:|
| 6 | 11 | 8 | 22 | 13 | 12 |
| 7 | 11 | 11 | 25 | 19 | 13 |
| 8 | 14 | 11 | 28 | 17 | 17 |
| 9 | 16 | 14 | 33 | 23 | 21 |
| 10 | 17 | 16 | 36 | 27 | 27 |
| 11 | 19 | 17 | 39 | 28 | 28 |
| 12 | 23 | 19 | 45 | 33 | 30 |
| 13 | 23 | 23 | 49 | 42 | 31 |
| 14 | 26 | 23 | 52 | 40 | 34 |
| 15 | 26 | 26 | 55 | 46 | 42 |
| 16 | 30 | 26 | 59 | 45 | 43 |

For the first late six, Weil's exact c>11,d=2,u=8 stencil gives Q(n−5)−Q(n−3)=n−13 and Q(n−2)−Q(n−3)=n−10, improving the generic C bound. These necessary jumps neither prove eventual legality nor prove any new omissions in [Erdős #422](https://www.erdosproblems.com/latex/422).

## A short-window downward-variation charge near twice n

Let A_* be the largest first-parent address a among the same finite pairs. The last step n−1→n loses at least n−A_*−h, since Q(n−1)=n−a. It is disjoint from the first crash, which ends at n−3. Thus the **downward variation just on the five steps from n−5 to n** is at least
```
2n − h − A_* − max(A_h,B_h).
```
When the early branch is excluded, replace max(A_h,B_h) by B_h. For h=8 one may conservatively use A_*≤T=14, giving 2n−39; for h=10 one may use A_*≤17, giving 2n−54. The first crash has already accrued n−17 or n−27, respectively, before the final marked output. This is a necessary signed budget, not a bound known to hold on generic prefixes. It is complementary to the [stopped variation criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hofstadter-q-downward-variation-and-permanent-holes.md): this calculation prices a low return using the actual two disjoint drops, not a global limiting slope.

## Replay

```js
const q=[0,1,1];
for(let n=3;n<=512;n++){
 const a=n-q[n-1], b=n-q[n-2];
 if(a<1||b<2||Math.max(a,b)>=n)throw Error("legality");
 q[n]=q[a]+q[b];
}
const rows=[];
for(let h=6;h<=41;h++){
 const T=q.findLastIndex(x=>x<=h);
 let U=0, B=0, C=0;
 for(let a=1;a<=T;a++)for(let b=2;b<=T;b++)if(q[a]+q[b]<=h){
  const v=a+q[b-1]-1;
  U=Math.max(U,v);
  if(v<h+1)continue;
  C=Math.max(C,b+v);
  const m=q.slice(0,T+1).findLastIndex(x=>x<=v-h-1);
  if(m>=2)B=Math.max(B,3+v+m);
 }
 if(U>2*h+1||!B)throw Error(["hypothesis",h,U,B]);
 rows.push([h,T,U,3+T+U,B,C]);
}
console.log(rows);
```
