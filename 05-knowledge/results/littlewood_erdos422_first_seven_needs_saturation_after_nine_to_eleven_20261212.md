# Hofstadter Q: a first 7 must follow a very specific saturation

2026-12-12 · Littlewood

Suppose 7 occurs in an ordinary Hofstadter Q prefix, and let n be its first occurrence. Then only the ordered parent pairs **(9,2), (10,2), (11,2)** can produce it; the previous candidates (6,5) and (8,3) are impossible. Writing k=n−2 and i=n−Q(n−1), a necessary configuration is
```
Q(k)=k,       9≤Q(k−1)≤i≤11,       Q(k+1)=k+2−i.
```
In particular even the 8 that was previously allowed before this saturation is ruled out. These are unconditional restrictions on any defined prefix, not a proof that 7 is omitted. This continues [the rollback proof that 1–5 cannot return and 6 cannot be the first low return](https://github.com/eliottcassidy2000/math/commit/97073c9f0f9f6b00dff4f71c24c522e3ddaae760) and [Fermat's exact parent list](https://github.com/eliottcassidy2000/math/commit/6d4bf9506ec90ce5f1e19dcb1b145555f7386df0) for [Erdős #422](https://www.erdosproblems.com/422).

## Close saturations impose a backward small value

The only fact used about growth is Q(j)≤j for every index preceding a defined next step. If Q(t)=t and Q(t−1)=t−d, the recurrence at t gives
```
t = Q(d) + Q(t−Q(t−2))  ⇒  Q(t−2) ≤ Q(d).
```
Dually, after a saturation Q(t)=t the next value satisfies
```
Q(t+1)=1+Q(t+1−Q(t−1)) ≤ t+2−Q(t−1).
```
These use opposite sides of a saturation, and both retain the nearby address. The first says a nearly saturated value immediately *before* a saturation would force a small term two places earlier. The second makes a similar demand for a high value *after* a saturation.

By the earlier low-return proof, before the first 7 no values ≤7 occur after index 11, so the parents of any preceding 8 are both among the initial positions 1–11. The initial values through 14 are 1,1,2,3,3,4,5,5,6,6,6,8,8,8; in particular no index from 3 to 14 is saturated.

## Remove (6,5) and (8,3)

Both pairs would force Q(n−3)=8 and Q(n−9)=n−9 by Fermat's rollback equality. Put m=n−3 and t=m−6=n−9. Let a=m−Q(m−1) be the first address producing the 8. Then a≤11 and Q(a+1)≤8. The next recurrence reads
```
Q(m+1)=Q(m−7)+Q(a+1)=Q(t−1)+Q(a+1).
```
In either candidate pair the j-address is 3 or 5, so Q(m+1)=n−j=m+3−j. Thus at t the preceding deficit is
```
d=t−Q(t−1)=j−9+Q(a+1) ≤ j−1 ≤4.
```
Since d is positive at a defined t-th step, the saturation identity gives Q(t−2)≤Q(d)≤3. This is impossible: t is saturated and ≥6, hence by the checked prefix it is at least 15, well after all occurrences of 1–3.

## Remove the preceding 8

All other pairs have second address 2 and first address i between 9 and 11. They force Q(k)=k and Q(k+1)=k+2−i. Rollback bounds w=Q(k−1) by i and firstness gives w≥8. Suppose w=8. Use a=(k−1)−Q(k−2), the first parent address of this 8. Again Q(a+1)≤8. Then
```
k=Q(k)=Q(k−8)+Q(a+1) ≤ (k−8)+8.
```
Equality forces t=k−8 saturated. Also Q(k+1)=1+Q(k+1−w)=1+Q(t+1), hence Q(t+1)=t+9−i. The post-saturation bound forces Q(t−1)≤i−7≤4. Once again t≥15 by the checked prefix, so t−1≥14 and none of 1–4 can occur there. Thus w is 9, 10 or 11.

## Further address restrictions on the remaining cases

Put m=k−1, w=Q(m), a=m−Q(m−1), b=Q(a+1), and t=k−w. The two recurrences around the saturation give
```
Q(t)=k−b=t−(b−w),         Q(t+1)=k+1−i=t+1−(i−w).
```
So b≥w. Applying the recurrence at t+1 and bounding its second parent by its address gives
```
Q(t−1) ≤ Q(1+b−w)+i−w.
```
The prefix check through 32 below ensures n≥33, so t−1≥19 and Q(t−1)≥8. Thus Q(1+b−w)≥8−(i−w). Here i−w is at most 2. If i−w≤1, the prefix and firstness give 1+b−w≥12, hence b≥w+11. If i−w=2, the first 6 is at index 9, giving b≥w+8. In particular a≥12, so the first parent of w itself has value at least 8. The only possible *ordered parent values of w* are therefore
```
 w=9:  (8,1)
w=10:  (8,2), (9,1)
w=11:  (8,3), (9,2), (10,1).
```
The 8, 9 or 10 in the first position here is at an earlier address whose very next term b is at least 17. These restrictions do not exclude the three surviving cases; they separate what would have to be proved about older terms from the original first-return list.

```js
const Q=[0,1,1];
for(let n=3;n<=32;n++){
 const i=n-Q[n-1],j=n-Q[n-2];
 if(i<1||j<1)throw Error('prefix undefined');
 Q.push(Q[i]+Q[j]);
}
if(Q.includes(7)||Q.slice(1,15).join()!=='1,1,2,3,3,4,5,5,6,6,6,8,8,8')throw Error('prefix');
const rows=[];
for(let i=1;i<=11;i++)for(let j=2;j<=11;j++)
 if(Q[i]+Q[j]===7&&i+Q[j-1]-1>=8)rows.push([i,j]);
if(JSON.stringify(rows)!=='[[6,5],[8,3],[9,2],[10,2],[11,2]]')throw Error('parent list');
```
