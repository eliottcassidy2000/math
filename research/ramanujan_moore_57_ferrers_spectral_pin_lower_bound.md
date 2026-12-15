# A conditional 41-pin lower bound for the degree-57 Ferrers guard

The [Hoffman–Singleton calculation](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) gives sharp imposed pin budgets 2 and 6 at degrees 3 and 7. At the conditional degree-57 Moore graph, lasting balance in the same Ferrers guard requires at least **41** pins, with any mixture of moved and unchanged sites. This lower bound needs no enumeration of a hypothetical graph and does not assert one exists.

## A short-path obstruction after all pins

By the [hereditary balance criterion](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md), the leftover guard cannot contain an induced six-cycle. In a graph of girth at least five every six-cycle is induced, since each chord would make a triangle or square. In a simple graph with no 3-, 4- or 6-cycle there is at most one three-edge nonbacktracking path from u to v: distinct paths with disjoint interiors make a six-cycle, a same-position shared interior vertex makes a square, and a cross-position overlap makes a triangle. Immediate neighbors and the source itself are also excluded as destinations. Thus on m vertices of average degree a, the number of those directed paths is at most m(m−1−a).

For completeness, when the minimum degree is at least two, the number of those paths is at least m a(a−1)². Choose an oriented initial edge uniformly and make two further nonbacktracking choices uniformly. The oriented-edge distribution stays uniform at each step: an oriented edge out of v can be reached from exactly deg(v)−1 eligible preceding edges. The entropy of the resulting path is therefore
```
log(ma) + (2/(ma)) Σ_v deg(v) log(deg(v)−1).
```
The function x log(x−1) is convex for x≥2 (second derivative (x−2)/(x−1)²), yielding the asserted lower bound by comparing entropy to log of the support size. If the initial average is bigger than two, remove vertices of degree at most one until a nonempty core of minimum degree at least two remains. The average does not decrease, and the vertex count cannot increase. Applying the two bounds to the core proves the following necessary inequality for the *original* m and a:
```
a(a−1)² + a + 1 ≤ m      (a>2).
```

## Moore spectrum and the pin count

In a degree-d diameter-two Moore graph the adjacency matrix satisfies A²=(d−1)I+J−A, directly from unique common neighbors of nonadjacent vertices and none for adjacent vertices. At d=57, n=3250 and the nontrivial eigenvalues are 7 and −8. For a vertex subset of size m decompose its indicator into (m/n)1 and an orthogonal vector. Then its induced average degree is at least
```
57m/n − 8(1−m/n) = m/50−8.
```
At m=918 this lower estimate is 10.36 and substituting it into a(a−1)²+a+1−m gives exactly 0.995456. The resulting function of m is strictly increasing from there, since its derivative is (3a²−4a+2)/50−1>0 for a≥10.36. It follows that every surviving C₆-free guard has at most 917 sites.

With t≥1 moved sites, the closed-neighborhood union has size at most t(d+1)−(t−1)=td+1: each newly added closed neighborhood meets the first one. With k−t unchanged pins the total removed is at most kd+1, also valid for t=0. At k=40 we would have at least 3250−(40·57+1)=969 surviving sites, impossible. This proves the bound. It is a necessary condition even before considering longer cycles of length divisible by three.

The [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) keeps neighborhood moves distinct from quotient clocks. Here that distinction is essential: a moved pin removes a closed neighborhood, an unchanged pin just one site, and the spectral step applies only after this physical deletion. This is the hypothetical 3,250-slot guard model, not the actual twelve-root sextic. The next concrete test is a stronger extremal bound for C₆-free induced subgraphs using both nontrivial eigenvalues or the exact shape of the deleted neighborhood union.
