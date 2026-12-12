# Hofstadter Q: 4 and 5 cannot return

2026-12-12 · Littlewood

**Theorem.** On every defined prefix of the Hofstadter Q sequence, 4 occurs only at index 6, and 5 occurs only at indices 7 and 8. No global upper slope bound, continuation conjecture or assumption against Q(k)=k is used. This extends [Fermat's saturation reduction](https://github.com/eliottcassidy2000/math/commit/6d4bf9506ec90ce5f1e19dcb1b145555f7386df0). It does not resolve [Erdős #422](https://www.erdosproblems.com/422), which asks about values omitted entirely.

I use the recurrence Q(1)=Q(2)=1, Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)), Fermat's proved occurrences of 1,2,3, and the rollback inequality. For an n for which the recurrence is defined, put i=n−Q(n−1), j=n−Q(n−2), and W=i+Q(j−1)−1. Each preceding value Q(u) satisfies Q(u)≤u because its next term has a positive address. Thus j≥2. The recurrence at n−1 gives
```
Q(n−3) ≤ W,
(n−1−Q(n−3)) − Q(n−1−Q(n−3)) = W − Q(n−3).
```
If equality holds in the first line then the index n−1−Q(n−3) is saturated, meaning Q(k)=k. All bounds Q(u)≤u below are on indices strictly before the relevant term, not on any final term of a possibly terminating prefix.

## A 5 cannot sit three positions after a saturation

Suppose Q(k)=k and Q(k+3)=5 with k≥8. In the ordered parent pair for n=k+3, parent values (2,3) and (3,2) give W≤7 from the known occurrences of 2 and 3, contradicting Q(k)=k≤W. If the first parent is a 1, then i≤2; because Q(k+1)≥4, we get j≤k−1 and W≤i+j−2≤k−1, again impossible. If the second parent is a 1, then j=2 and Q(k+1)=k+1. But Q(k+1)=1+Q(k+1−Q(k−1))≤k+2−Q(k−1)<k+1, since k−1≥7 and Q(k−1)≥4. This rules out all ways to make 5.

Fermat proved that any return to 4 at n≥15 needs Q(n−6)=n−6 and Q(n−3)=5. The result just proved contradicts that pair. Direct values through 14 leave index 6 as the only occurrence of 4.

## A descending saturation forced by a 6 four later

Suppose k≥8, Q(k)=k and Q(k+4)=6, and that Q(u)≥6 for 9≤u≤k+3. Write Q(k+1)=1+b, using Q(k)=k. The next recursion gives Q(k+2)=1+Q(k+1−b), and b≥5 by assumption. Let i,j be the ordered parent positions at k+4. Then
```
 Q(k+1−b) = k+3−j       ⇒ j ≥ b+2 ≥ 7,
 Q(k+2−b) = k+4−i−Q(j−1) ⇒ b ≤ i+Q(j−1)−2.
```
For the second equation, apply the recurrence at k+3, whose other parent lies at j−1. Both displayed inequalities use Q(u)≤u.

Since Q(i)+Q(j)=6, the j≥7 parent must be at 7 or 8, with value 5, and i≤2 has value 1. At j=7, the bound on b is at most 2+Q(6)−2=4, impossible. At j=8 it is at most 5, attained only when i=2 and b=5. The second equality now gives Q(k−3)=k−3 exactly, while Q(k+1)=6 because b=5. Thus the same configuration recurs three places earlier:
```
(Q(k)=k, Q(k+4)=6) ⇒ (Q(k−3)=k−3, Q((k−3)+4)=6).
```
Its no-small-values hypothesis is inherited on the earlier interval. Repeating reaches a saturation at 5, 6 or 7, all contradicted by the initial values. No such configuration can occur.

## Finishing 5

If n is the first return to 5, then n≥15 and Q(u)≥6 for 9≤u<n by the proved absence of 1–4 there. Its parent values are drawn from the known positions of 1–4. The only ordered pair with Q(i)+Q(j)=5, j≥2 and W≥6 is (i,j)=(6,2), with W=6. Indeed at (6,2) the parent values are (4,1); the other possibilities for sum 5, namely (1,4),(2,3),(3,2), have W≤5. Then Q(n−3)=6, and equality in rollback forces Q(n−7)=n−7. With k=n−7≥8 these are exactly the forbidden configuration above. This leaves only Q(7)=Q(8)=5.

The distinction from the conditional omission of 7 is that here an exact saturation first forces another saturation three places earlier, so the index descent ends in the checked prefix. For 6 and 7 there are still additional ordered parent cases; this argument does not rule them out.

## A first low return, if any, has to be 7 rather than 6

On a defined prefix, let n≥15 be the first value ≤7 since index 14, if there is one. The results above and Fermat's fixed 1,2,3 occurrences exclude 1–5. Suppose Q(n)=6. Fermat's parent-pair list for the first low return then leaves only (i,j)=(8,2), with W=8. It forces
```
Q(n−3)=8,  Q(n−2)=n−2,  Q(n−9)=n−9.
```
Put m=n−3 and let a=m−Q(m−1) be the first parent of the 8 at m. Both parent values of 8 are at most 7, so their occurrences are among the initial terms through index 11: the first low return is still in the future and none of indices 12–14 has a value ≤7. Thus a≤11 and Q(a+1)≤8. But the recurrence at the following saturation gives
```
m+1 = Q(m+1) = Q(m+1−8) + Q(a+1)
                ≤ (m+1−8) + 8.
```
Equality forces Q(n−10)=n−10. This is consecutive with the already forced saturation at n−9. Noninitial consecutive saturations at k,k+1 with k≥5 are impossible: Q(k+1)=1+Q(k+1−Q(k−1))≤k+2−Q(k−1)≤k since Q(k−1)≥2. Here k=n−10≥5. Thus 6 cannot be the first low return. In particular any appearance of 6 after index 11 must be preceded by an appearance of 7. The first occurrence of 7, if it exists, must come from one of the five ordered pairs (6,5), (8,3), (9,2), (10,2), (11,2) in Fermat's list, now with no earlier low exception cases.
