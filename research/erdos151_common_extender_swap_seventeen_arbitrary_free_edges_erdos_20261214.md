# Erdős #151: seventeen arbitrary free edges at order 40 by a common-extender swap

**Theorem.** If G has maximum degree nine, n≥40 and at most seventeen edges in no triangle, then G has a safe ten-set: one containing no ambient-maximal clique of order at least two. No matching or regularity hypothesis is needed. If no free edge touches any degree-nine vertex, the allowance rises to **twenty-five**. This is a swap theorem, not a one-vertex neighborhood extension; [unrestricted #151](https://conjectures.io/problems/erdos151-erdos-151) remains open.

The [clean twin swap](https://github.com/eliottcassidy2000/each-problem/blob/56f5d993bd8fe94f1fa4b8f08052043086992c89/erdos-151/twelve-arbitrary-free-edges-order-forty.md) groups clean ordinary visitors by a shared link edge. Here we group them by *one common omitted endpoint*: visitors on different link edges may be inserted together. Simple exceptional visitors sharing that endpoint can join too. The count uses the actual ordinary population u−b, so its three-contact baseline is 3(u−b), before exceptional incidences are added.

## The swap and the incidence budget

At a degree-nine center v write S=N(v), U=V−N[v], u=|U|≥30, j=the number of isolated sites in G[S], and T=the remaining sites, of cardinality t=9−j. Then j is the number of free edges at v. An exceptional visitor in U has a free edge into S. Let b count the exceptional visitors; b≤f−j for total free-edge count f. All ordinary visitors must see a link edge or S extends to a safe set. Call an ordinary vertex clean if its only contacts into **T** are the two endpoints of a link edge. Let C count clean vertices. Write I and P for the numbers of exceptional vertices with zero and one contact into T, respectively; M is the total number of exceptional contacts into T. Let e be the number of edges in G[T] and Δ=Σ_(a∈T)(9−deg_G(a)). Then
```
e ≥ ceil(t/2),   M ≥ 2(b−I)−P,
C ≥ 3(u−b) − 8t + 2e + Δ + M.
```
The last inequality is exact bookkeeping: the available T-to-U capacity is 8t−2e−Δ, each clean vertex uses two ordinary contacts, and each other ordinary visitor uses at least three. No exceptional vertex is required to meet T.

For each active vertex a, remove a and all j isolates from S. Every clean visitor whose link edge contains a, and every exceptional visitor with a as its sole T-neighbor, can be added simultaneously. Indeed every added vertex sees a; its remaining old neighbors in T, if any, are adjacent to a. Any clique containing an added vertex can therefore be extended by the omitted a, regardless of which edges exist among the added vertices. A clique wholly in the retained old sites extends by v. Under failure, each active vertex can thus sponsor at most j+1 visitors. Sum over a to obtain
```
2C+P ≤ (j+1)t.
```
A clean visitor has two possible sponsors; a simple exceptional visitor has one.

## Marked maximum-degree center

If any degree-nine center has j≥1, choose it. Assign each inactive exceptional visitor (one missing T) to an isolate reached by one of its free edges. Every group is independent, since two vertices connected to the same isolate by free edges cannot be adjacent. A group of j+1 together with T gives a safe ten-set. Hence under failure I≤min(b,j²). Also P≤b−I. The preceding displays yield
```
2C+P ≥ 6u − 3(b+I) −14t + 2(t mod 2).
```
At f≤17, substitute u=30 and b=17−j and the consequent largest possible I. Subtracting the upper bound (j+1)t gives, for j=1,...,9, the strictly positive margins
```
1, 6, 3, 9, 28, 53, 76, 105, 132.
```
Therefore a marked center always supplies the swap or the independent group.

## All maximum-degree centers unmarked

Now j=I=0, t=9, and each exceptional vertex with a single neighbor in T has a free edge to that neighbor, which is deficient. The single-sponsor upper bound forces at most one such exceptional visitor per site, so P≤Δ. Furthermore, every deficient marked site is incident to at most six free crossings: its degree is at most eight, it sees v, and it has a link neighbor. Selecting one crossing per exceptional vertex gives Δ≥ceil(b/6). In this case keep the deficiency instead of replacing P by b:
```
2C+P ≥ 6u−2b−16t+4e−P+2Δ
       ≥ 56−2b+ceil(b/6).
```
This exceeds nine for every b≤25, contradicting 2C+P≤9. This proves the second allowance and includes the unmarked case of the first.

## Integer margins replay

```js
const got=[];
for(let j=1;j<=9;j++){
 const t=9-j,b=17-j,I=Math.min(b,j*j);
 const margin=180-(j+15)*t+2*(t%2)-3*(b+I);
 if(margin<=0)throw Error("marked margin");
 got.push(margin);
}
if(String(got)!=="1,6,3,9,28,53,76,105,132")throw Error("table");
for(let b=0;b<=25;b++)if(56-2*b+Math.ceil(b/6)<=9)throw Error("unmarked margin");
```

## Unmarked refinement: twenty-seven by comparing two centers

Assume still no free edge touches any degree-nine vertex. If f≤27 and there is no safe ten-set, the previous unmarked count forces b≥26 at every maximum-degree center. Keeping e in that count now gives Δ+4(e−5)≤2b−47≤7, while Δ≥ceil(b/6)≥5. It follows that e=5 and Δ≤7. In particular the link has maximum degree two and contains a full-degree site a.

Choose one distinct free crossing per exceptional outsider at the original center v. In the degree-nine neighborhood at a, all but at most f−b_a≤1 of the graph's free edges cross its boundary, since b_a≥26. Of v's selected crossings, at most twelve can cross a's boundary via a neighbor of a **inside S**: a has at most two such neighbors, and each can be the inside endpoint of at most six selected free crossings (it is deficient and sees v and a link edge). Thus a must see at least b−1−12≥13 distinct old outside endpoints, contrary to its degree. The unmarked allowance is therefore 27. The general result with a marked maximum-degree vertex remains 17.
