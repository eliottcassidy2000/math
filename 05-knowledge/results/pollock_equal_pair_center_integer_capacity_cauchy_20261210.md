# A fixed paired center has sharp integer coverage O(X/√log X)

December 10, 2026. This concerns actual integer targets in the [five-tetrahedron problem](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not residue images. It addresses a different palette from the [fixed-ratio obstruction](pollock_proportional_center_sieve_cauchy_20261210.md): permit the singleton to vary freely and let both symmetric pairs have the same center a. Even a fixed finite bank of such centers chosen anew at scale X misses density one.

Let T(x)=(x³−x)/6 for x≥1. With center a and radii 0≤u,v<a, the available integers are

    N=4T(a)+a(u²+v²)+T(c),       c≥1.

For each a with any target ≤X, necessarily a=O(X^(1/3)). There are O(X^(1/3)) possible c. The number of distinct sums of two squares u²+v² is O(a²/√log(2a)), by the [Landau estimate](https://pure.mpg.de/rest/items/item_3122284_3/component/file_3122285/content#page=1). Hence a bank A of centers covers at most

    O(X^(1/3) ∑_(a∈A, a≪X^(1/3)) a²/√log(2a)).

One center therefore covers at most O(X/√log X), with an absolute implied constant. So a bank covering any fixed positive proportion of [1,X] requires Ω(√log X) centers. The sum condition is stronger if many centers are well below the target scale.

## One center attains that order

Fix a prime p≥5 and let a=p. Among c=1,…,p, the count of distinct T(c) mod p is exactly

    V_p = (2p + χ_p(−3))/3.

For a proof, work with f(x)=x³−x, since 6 is invertible. The ordered distinct pairs with f(x)=f(y) are the solutions to x²+xy+y²=1 off the diagonal. The affine conic has p−χ_p(−3) points: after multiplying by four it is (2x+y)²+3y²=4, so it is either the split product curve or a nonzero norm fiber from F_(p²). Let d be the number of diagonal points. The d critical inputs give d distinct values with exactly two distinct preimages, because their respective third roots are −2x and their values are −2x/3. All other fibers have size 0,1,3. Counting inputs and ordered distinct pairs now gives V_p=(2p+χ_p(−3))/3, independently of d.

Choose one c per residue in the image, and for each let s vary through every sum of two squares ≤(p−1)². Each has a representation satisfying the radius bounds. Different c in this selection give disjoint residue classes of N modulo p, and different s within one class give different integers. All values satisfy N≤2p³, and their exact count for this restricted construction is

    V_p · #{0≤s≤(p−1)² : s is a sum of two squares}
      ∼ (2 K_LR / (3√2)) · p³/√log p,

where K_LR is the Landau–Ramanujan constant. For every sufficiently large X, Bertrand's postulate gives such a center p comparable to X^(1/3) with 2p³≤X. Thus the upper bound for the best single center is order-sharp. This result counts many exact targets, but does not imply pointwise coverage by any bank of centers.

## Finite residue check

```js
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,97,193]){
 const mod=x=>(x%p+p)%p;
 const V=new Set(Array.from({length:p},(_,x)=>mod(x*x*x-x)));
 const split=Array.from({length:p},(_,x)=>mod(x*x)).includes(p-3);
 if(3*V.size!==2*p+(split?1:-1))throw Error("cubic image at "+p);
}
```
