# No weight-86 Moore eigenword can use multiple coefficient pairs

Conditional on Moore-57. Continue [the named-slot mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/245f7ab3326c90b2d8a1343afaeebbbab0e1b010/concepts/marked-path-jet-comparison/moore-odd-eigenleg-85-variance-and-triple-cost.md) and [Weil's weight-86 floor](https://github.com/eliottcassidy2000/math/blob/1d6f979ac9b689f6246ea5e42f7d025a3c8550d8/research/weil-moore-odd-support-86-coefficient-pair-extrema.md). Unlike the floor, the following uses equations at marked vertices as well. It applies to either eigenvalue lambda equal to +7 or −8 after reduction.

**Result.** In characteristic at least five, the following is the only candidate diagram for a weight-86 eigenword using more than one opposite coefficient pair, and the last slot count below rules it out. It forces characteristic five. Up to a nonzero scale its support consists of 56 marks of value 1, 29 leaves of value −1, and one mark of value −2 adjacent to all 29 leaves. Every one of the 28 exterior neighbors of that exceptional mark sees exactly two of the 56 marks, partitioning them into pairs. For a one-pair word, weight 86 is impossible when every integer congruent to lambda has absolute value at least four. In characteristic eleven the cubic boundary also fails. Thus both legs in every prime characteristic at least eleven have weight at least 87. No weight-86 word is constructed.

## Leaf budget keeps the exact coefficients

In Weil's notation s=86, h=28, K=29. At a mark v write c(v) for its number of opposite-coefficient marks, d(v) for its support degree, and E(v) for the sum of d(w)−1 over its support neighbors. Since t(v) is at most c(v), the singleton-slot bound gives d(v)−E(v)≥29−c(v). Each neighbor that is not a leaf costs at least one in E(v), so v has at least 29−c(v) leaf neighbors.

For a leaf w at v, the same inequality on w gives c(w)≥27+d(v), since d(w)=1 and E(w)=d(v)−1. Thus if v has at most c opposite marks then its leaves lie in classes whose opposite classes have at least 56−c marks, since d(v)≥29−c. Eigen-equations at leaves read x_v=lambda x_w exactly.

Use the smallest class size m (including a missing sign) and largest M. From Weil's extrema and cut inequalities, m≤21, M+m≥56, and the sum of the smaller classes is ≥28. Apply the leaf bound to the entire opposite class of a size-m class, of size j>0. There is only one class of size at least 56−m, since two plus the two other classes of size at least m would require at least 112 marks. Write b for the size of its opposite class. Distinct centers cannot share leaves, so j(29−m)≤b. The size-m class is not the opposite of the large class: otherwise j=M and b=m, contradicting the displayed inequality. Hence m and j are in a distinct pair, and b≤86−(M+m+j)≤30−j. It follows that j(30−m)≤30, which with j≥m and m≤21 forces m≤1 and j=1.

Now M≥55 and b≥28 by the leaf requirement. At most three marks lie outside this large pair. All such marks have c(v)≤3 and hence at least 26 leaves whose opposite coefficients lie in a class of size ≥53. The large class is the unique such class since M≥55. Therefore, naming its coefficient a, all marks outside the large pair have coefficient −lambda a by the leaf equation. There can be no two opposite classes among them, so m=0 and the lone mark of the size-j class is the only mark outside the pair. Then M≥56 and b≥29 with M+b=85, giving M=56,b=29.

Call the remaining mark z. It has at least 29 leaves and d(z)≤M−K+2=29 by Weil's degree bound. Thus all 29 opposite-large marks are leaves at z. The 28 remaining neighbor slots at z are exterior; none can be singleton because c(z)=0. Each costs at least one excess, and total excess is 28. Hence each sees z and exactly two marks of coefficient a, and their outside equation forces lambda=2 in the field. For either +7 or −8 this means characteristic five.

## The candidate diagram cannot occur, even in characteristic five

Fix a mark of coefficient a. Its 29 opposite-large marks have no support neighbors except z, and all 29 have z as their common neighbor. They therefore occupy 29 distinct neighbor slots of the chosen mark: a reusable slot would be a second common neighbor for a pair of leaves. The slot containing z is different from all 29, since it is adjacent to z and hence cannot neighbor a leaf of z by triangle-freeness. Each of the other 27−d slots exterior to the support, where d is the chosen mark's degree in the size-56 class, sees only coefficients a. A cancelling one must see at least five marks in characteristic five, costing at least three excess receipts. Thus 3(27−d)≤28, or d≥18 for every vertex in the size-56 class. Girth at least five and minimum degree at least 18 would give at least 1+18+18·17=325 vertices by the disjoint first two neighborhoods of a vertex. Contradiction.

## One pair and the signed degree moment

If the two counts are a,b (here a,b are integers, not coefficients), then an exterior nonsingleton slot spends at least two excess receipts since a three-input sum of signs cannot vanish. For each vertex v, with opposite shore size k, the same-shore degree d0(v) therefore satisfies
```
2 d0(v) ≥ 86 − 2k + E(v).
```
Sum over both shores, using sum E=sum d(d−1) and d0≤d:
```
sum_v d(v)(3−d(v)) ≥ (a−b)².
```
Every d≤3 has signed neighbor sum in [−3,3]. If lambda has no such representative then every d≥4, and the left side is strictly negative. If the least absolute representative of lambda is exactly three, all degrees must be three, counts equal, and all interior edges same-shore; hence the representative must be +3, not −3. For −8 mod 11 the only candidate is therefore cubic, with 43 marks per shore and E(v)=6. At each vertex exactly 43 exterior slots are singleton (at least 57−3−(28−6)/2=43, and at most 43 opposite partners). Those slots exhaust all opposite marks. Its other 11 exterior slots therefore contain only same-sign inputs and, by equality in the excess budget, exactly four marks each. Their sum cannot vanish modulo eleven. This eliminates the cubic candidate.
