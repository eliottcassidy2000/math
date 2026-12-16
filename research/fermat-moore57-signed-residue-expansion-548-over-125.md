# A signed four-cell residue raises the conditional Moore-57 factor bound to 4.384

In any two spanning 29-factors covering a hypothetical degree-57 Moore graph, one has edge expansion at least **548/125 = 4.384**. This strictly improves the [two-diagonal spectral estimate 33/8](https://github.com/eliottcassidy2000/math/blob/f69f79dd3fb1c4bea16de4c8d07e88ef83fa420a/research/moore57-complementary-factors-two-diagonals-expansion.md) and the centered estimate 35/8. The extra gain comes from a mod-four constraint on the signed contact residues, not from a better continuous mixing inequality.

Let N=3250, adjacency A, and two smaller shores of sizes s,t with cut spins x,y in {±1}^N. Put z=x*y coordinatewise, and X=sum x, Y=sum y, Z=sum z. The number B of edges that cross both cuts (the two opposite cell contacts) is
```
8B = 57N − x^T A x − y^T A y + z^T A z.
```
Write u=N/2−s, v=N/2−t; then X²=4u², Y²=4v². The spectrum 57,7,−8 gives
```
B = (35/8)N − (25/N)(u²+v²) + M/8,
M = [7N +50X²/N−x^T A x] + [7N+50Y²/N−y^T A y] + [z^T A z+8N].
```
The first two brackets are nonnegative and the last is at least Z²/50.

## Integral contact residue

Define a=(7I−A)x, b=(7I−A)y, r=(A+8I)z. At each vertex a and b are even and r is odd. The count of neighbors with spin pair (+,+) is (57+(Ax)_i+(Ay)_i+(Az)_i)/4, an integer. Consequently
```
r_i = z_i + a_i + b_i mod 4.
```
It follows pointwise that a_i²+b_i²+r_i² >= 1+2|r_i−z_i|. If |r_i|>=3 then r_i²−1>=2(|r_i|+1). If |r_i|=1 and r_i differs from z_i, at least one of the even a_i,b_i has absolute value at least two. Summing and using sum(r−z)=64Z gives a joint lower bound N+128|Z| for the squared norms.

The eigenvalues of 7I−A are −50,0,15; those of A+8I are 65,15,0, with constants first in both lists. Removing the constant components therefore gives the exact identity
```
15 M = ||a||²+||b||²+||r||² − Z² − (10000/N)(u²+v²).
```
In particular
```
M >= max(Z²/50, (N+128|Z|−Z²−(10000/N)(u²+v²))/15).
```
Without the mod-four neighbor constraint the oddness of r alone gives M>=50 for all u,v: use z^T A z+8N >= max(Z²/50,(N−Z²)/15), whose two arguments meet at Z²=2500.

## Uniform exact bound

Set c=548/125. In either 29-factor a shore of size s has boundary at least s(22−s/65), by the full graph's Laplacian gap and the missing degree 28. Thus if both factors violate c, choose their violating shores with 0<=u,v<=479. Every common cut edge is paid by at least one of the two factors, so B<c(s+t). We prove the reverse.

* If u=v=0, then Z=2 mod 4, because Z=4|S∩T|−N. For 2<=|Z|<=126 the mod-four bound gives M>=3502/15. For |Z|>=130 use Z²/50 instead. Hence B>14247, and integrality gives B>=14248=cN.
* If 1<=u+v<=5, then for |Z|<=128 the term 128|Z|−Z² is nonnegative, and outside that range the Z²/50 bound is stronger. Thus M>211. The loss (25/N)(u²+v²) is at most 25/130. Adding c(u+v) leaves more than the needed (c−35/8)N=29.25.
* If u+v>=6, use M>=50. For f(w)=cw−w²/130 on [0,479], both f(6) and f(479) are greater than 26; concavity gives f(w)>26 for 6<=w<=479. If u,v<=5 then f(u)+f(v)>26 as well since their sum is at least six. Thus f(u)+f(v)+50/8 >29.25.

All three cases contradict B<c(s+t). The same selected factor has the exact restricted three-or-more shore cut minimum 83, by the earlier small-shore argument. Existence of Moore-57 and optimality of the expansion bound are both open.

The signed constraint uses the same four-cell contact table as the spectral proof but retains a physical integer label that a sum of real norms forgets. It does not recover the actual two individual contacts or a Moore graph.