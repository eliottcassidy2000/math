# The Collatz descent certificate must be flat at the reciprocal end

Use the shortcut map T(n)=n/2 on even n and T(n)=(3n+1)/2 on odd n. Let h(n) be the first entry time into {1,2} when it exists. The standard reciprocal embedding n↦1/n retains an end that the finite parity chart does not. There is a sharp distinction between what this end can express and what a different smooth structure can prove.

## Exact smooth criterion on the ordinary line

The Collatz conjecture is equivalent to existence of an ordinary C-infinity function F on [0,1] satisfying

```
F(0)=0,       F(1/n)>0 for every positive integer n,
F(1/T(n))>F(1/n) for n>2.
```

In fact the same criterion with only continuity is already equivalent. If a positive orbit never reaches {1,2}, its F-values strictly increase, so it cannot revisit a vertex. Hence its integer values tend to infinity (only finitely many lie below any fixed height), making its reciprocal values tend to zero. Continuity then makes F tend to zero, contradicting the positive first value.

For the converse, assume the conjecture and let a_n=exp(−(h(n)+1)^2). Then a_{T(n)}>a_n for n>2. The estimate T(x)≥x/2 implies h(n)≥log₂(n/2). Thus a_n decays faster than every inverse power of n. For each n choose a bump centered at 1/n, equal to one at its center, with radius 1/(10n²). These supports are disjoint. Multiply each bump by a_n and sum on the real line. The order-k derivative on its support is bounded by a constant depending on k times a_n n^(2k), which is smaller than any power of the reciprocal coordinate as it tends to zero. Extending by zero at and left of zero therefore makes a smooth function with all derivatives zero at zero. Restrict it to [0,1]. This is a conditional construction from the currently unknown h, not a proof of descent.

**Flatness is forced, not just convenient.** If a smooth certificate had a first nonzero Taylor coefficient F(s)=a s^m+o(s^m) at zero, positivity would give a>0 and m≥1. Along odd n, n/T(n) tends to 2/3, so the quotient F(1/T(n))/F(1/n) tends to (2/3)^m<1. This contradicts the required inequality. Consequently no analytic germ at zero, or any smooth germ determined by its Taylor series there, can be this certificate.

There is also a concrete accumulation requirement. For every odd n>1, the reciprocal of T(n) lies strictly inside [1/(2n),1/n], and
```
F(1/(2n)) < F(1/n) < F(1/T(n)).
```
The first inequality is the even step 2n↦n; the second is the odd step n↦T(n). There must be an interior maximum on each such interval. Choosing n=3^j gives disjoint intervals and maxima accumulating at zero. This rules out even an eventually monotone continuous formula for the certificate.

## Three topologies keep three different pieces

**Finite directed views.** The earlier [tournament flag and horned-sphere audit](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/hardy_alexander_horned_flag_and_tournament_spectrum_20261213.md) keeps an abstract directed complex fixed while its ambient complement changes. For Collatz, the forward-invariant sets are the open sets of its reachability topology. The closure of {1} is exactly the set of positive integers eventually reaching 1: the smallest open neighborhood of n is its forward orbit. After collapsing mutual reachability, cycles become single points. There is a related distinction in tournaments: a transitive total order gives a chain reachability topology, a strongly connected board gives the indiscrete one, and a discrete reachability topology would require no comparisons between distinct points, not just a transitive tournament. Neither finite intrinsic flag data nor a different ambient embedding supplies the positive boundary condition in the criterion.

**The full 2-adic parity topology.** The [Bernstein–Lagarias conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) identifies T on the 2-adic integers with the full one-sided binary shift. There is no continuous real certificate nondecreasing along all positive integer steps and strictly increasing at even one such step. The weak inequality already extends from the dense set of positive integers (even after excluding finitely many) by continuity. Periodic parity words give a dense set of periodic points. The weak inequality is equality at every point of every periodic orbit by going once around it, and therefore equality everywhere by continuity. In fact any continuous invariant is constant, since the full shift has a dense forward orbit (concatenate all finite words). Thus a certificate on the reciprocal end cannot extend continuously to the full parity topology.

**The positive inverse-tree end.** Unfold positive inverse words from any root, keeping the words distinct even if a numerical cycle is revisited. A vertex divisible by 3 has only the even inverse 2z and continues forever that way, so its cylinder is a singleton end. If a vertex is a unit modulo 3, some j in 0,…,5 sends it under 2^j to 5 mod 9; at that address the odd inverse (2z−1)/3 is divisible by 3. The same six doublings let it reach 2 or 8 mod 9, where the odd inverse is again a unit. In any unit cylinder one therefore finds both isolated ends and at least two unit extensions within six further inverse steps (one all-even, one taking the odd inverse and then padding with even steps). For a unit root the isolated ends are countable and dense, and the closed set of forever-unit ends is a nonempty perfect totally disconnected compact space, hence a Cantor space. For a root divisible by 3 there is just one end. This gives an exact tame description of the intrinsic ends. It involves no claim about a wild embedding of the tree or about all positive integers belonging to the basin.

Alexander’s [original horned-sphere construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) is a change in the complement of an embedding. The distinction used here is parallel but not an identification: the reciprocal end keeps escape to infinity visible, the parity completion destroys the possibility of a continuous one-way height, and neither gets stronger merely by changing a smooth atlas.

## The marked adjacent pairs

| Seed pair | First common vertex | Steps to that vertex in the listed order | First strict descent below each seed |
|---|---:|---:|---:|
| {3,4} | 4 | (3,0) | (4,1) |
| {10,11} | 10 | (0,5) | (1,5) |
| {31,32} | 8 | (64,2) | (56,1) |

In the first two cases the meeting point is itself a seed; in the third it is neither seed. Merging the tails therefore forgets two independent approach lengths, and even for one seed the first join need not be its first descent. This is separate from the independently certified length-(32,32) square-join pair and the [third-join exclusion through 76](https://github.com/eliottcassidy2000/math/blob/09f4a2928d7b4a23a5300f0058fe5c9f5439e673/research/collatz-third-square-join-exclusion-76-landing-four-closed.md). The shared numerals do not identify the two problems.

```js
const T=x=>x%2?(3*x+1)/2:x/2;
function orbit(x){const A=[x]; while(x!==1){x=T(x);A.push(x);}return A;}
const out=[];
for(const [x,y] of [[3,4],[10,11],[31,32]]){
 const A=orbit(x),B=orbit(y),z=A.find(n=>B.includes(n));
 out.push([z,A.indexOf(z),B.indexOf(z),A.findIndex(n=>n<x),B.findIndex(n=>n<y)]);
}
if(out.map(x=>x.join()).join(";")!=="4,3,0,4,1;10,0,5,1,5;8,64,2,56,1")throw Error(out);
```

**Open target:** produce a positive flat reciprocal height by an explicit construction that does not use first-entry times or assume descent. Any proposed construction must simultaneously allow those accumulating interior peaks and prove the inequalities on every positive integer edge. Neither the equivalence nor the end classification supplies such a construction.
