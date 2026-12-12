# Which tournament symmetries can glue a ternary Moore tower?

Dec. 12, 2026. **PROVED finite and inverse-limit dictionary.** This extends [the Berggren balanced-ternary odd covers](nested_bucket_ternary_moore_cover_berggren_20261208.md) and [the independent cyclic-module symmetry recursion](session311_recursive_symmetry_20261113/WREATH_ATLAS.md). The new point is a complete conjugacy and three-boundary gluing criterion, not just that both sides have 3^k labels.

## Separate the four-port tree from graph degree

An interior Berggren address has its parent and three children. As an unlabeled rooted tree it is one half of the 4-regular Cayley tree of the free group F₂ after deleting an edge; the root has three outgoing tree neighbors. A topological pair of pants has fundamental group F₂. This identifies the abstract recursion, not a group law on the Berggren triples. No infinite graph of degree four is being called degree two. The degree-two Moore graphs here are the finite odd cycles. Take an odd base C_m, put 3^k addresses above each base vertex, and after one base lap apply a permutation g of the addresses. The lift is connected exactly when g is a 3^k-cycle; then its graph is C_(m3^k), of degree two, and meets the ordinary Moore bound. A connected locally finite graph of finite diameter is finite; the tower is infinite, not a single infinite finite-diameter Moore graph.

## What the tournament can see

Orient the three children cyclically at every node. On the leaves, orient pairs by their first different child. The automorphism group W_k is the recursively cyclic group W_(k−1)^3 ⋊ C₃: the three top blocks are the maximal proper modules, and this recurses. In particular |W_k|=3^((3^k−1)/2). For g∈W_k let s_i(g)∈F₃ be the sum of all local child rotations at depth i, with i=0,…,k−1. These are group homomorphisms because composition only permutes the vertices whose rotations are summed.

**A rotation is a full 3^k-cycle iff each s_i is nonzero; two full cycles are conjugate in W_k iff all their s_i agree.** Induct: g must rotate all three top blocks, and its first return to one of them is the product of the three sections in their traversal order. The sums for this product are the deeper sums of g. Under conjugation by an element acting separately on the three blocks, two sections can be set to the identity and the remaining section becomes that product (choose a starting block, and transport coordinates along the first two steps). The residual conjugacy is exactly conjugacy of the product in W_(k−1); conjugating by a root rotation just moves the starting block and changes the product by conjugacy. This proves both assertions. Conversely every sign vector occurs by this same normal form.

Thus:
- Full monodromies have **2^k directed classes**, indexed by s∈{±1}^k. If a base reflection may reverse g, simultaneous sign reversal is the only additional identification, giving **2^(k−1)** classes.
- The *regular cyclic subgroups* have the same 2^(k−1) conjugacy classes: replacing a generator by a unit power multiplies every component by the same sign modulo 3. Each full cycle's centralizer in W_k is ⟨g⟩, since that is already its centralizer on all leaves. Its subgroup normalizer has order **3^(2k−1)**: among its φ(3^k) generators exactly 3^(k−1) have the original signature and hence are conjugate to g. The number of actual regular cyclic subgroups is therefore 2^(k−1)·3^((3^k−1)/2−2k+1).
- For the ordinary balanced-ternary odometer the normalizer consists exactly of x↦ux+b mod 3^k with u≡1 mod3. Any normalizer of a regular cyclic permutation in the full symmetric group is affine in its orbit coordinate. The slope u induces the same multiplier on every child difference mod 3; it preserves the cyclic orientation iff u≡1. In particular a rotation-clock reversal is not one of the tournament symmetries. The inverse-limit translation clock is Z₃, which is torsion-free, even though all its finite clocks are 3-power torsion. This is different from asserting that their full recursive automorphism group is procyclic.

## The actual three-cuff compatibility

On an oriented pair of pants, choose boundary loops with ghj=1. A degree-3^k cover with these holonomies is connected and has each boundary lift connected precisely when all three permutations are full cycles (full cycles already imply transitivity of the group). With cyclic-tournament-preserving monodromies, **the three directed signatures must be identical**: three elements of {±1} sum to zero in F₃ iff all three agree. Conversely given any two full monodromies g,h of the same signature, j=(gh)^−1 is a full monodromy of that same signature. The cover is then connected and has three boundary components, so its genus is (3^k−1)/2 by multiplicativity of Euler characteristic. More generally, a mismatch at any one depth makes the third boundary lift disconnected even if the first two are connected. This is genuine gluing data kept by a recursively oriented tournament; the isolated odd-cycle isomorphism type does not keep it. It is not a gluing theorem for infinite ordinal colorings.

For the tetrahedron/Petersen comparison, [Damerell](https://doi.org/10.1017/S0305004100048015) rules out degree at least three at diameter at least three; degree three still has K₄ at diameter one and Petersen at diameter two. The five-point symmetry of the Petersen duad model, including simple A₅, acts on an **unoriented** adjacency relation. It cannot be retained as a faithful tournament symmetry: any involution of a finite tournament would swap two vertices and reverse their arc. In the natural S₅ action on the ten duads, a subgroup preserving *some* tournament has order at most five. Its order is odd and divides 120; order 15 would be cyclic by Sylow and require an element of order 15, impossible on five points. A C₅ action does preserve a tournament: orient one representative unordered pair in each of its orbits and transport, with no swap stabilizer. In the tetrahedral port model, A₄ can retain its cyclic C₃ quotient after discarding the Klein-four kernel, not its whole symmetry as directions. The local use of the Fermat prime 5 here is the pentagonal rotation and its subgroup, not a proof of the classification or of the empty degree-57 case.

## Exact depth-two replay

```js
const mod=(x,m)=>(x%m+m)%m;
const rot=(a,b)=>a.map(x=>b[x]);
const group=[0,1,2].flatMap(u=>[0,1,2].flatMap(a=>[0,1,2].flatMap(b=>[0,1,2].map(c=>{
 const v=[a,b,c],p=Array.from({length:9},(_,i)=>mod(i%3+u,3)+3*mod((i/3|0)+v[i%3],3));
 return [p,u,mod(a+b+c,3)];
}))));
const key=x=>x.join('');
const sig=new Map(group.map(([p,a,b])=>[key(p),[a,b]]));
const cyc=p=>{let x=p[0],l=1;while(x){x=p[x];l++;}return l===9;};
const full=group.filter(([p])=>cyc(p));if(full.length!==36)throw Error("count");
for(const [p,a,b] of full)for(const [q,c,d] of full)if(cyc(rot(p,q))!==(a===c&&b===d))throw Error("pants");
const h=Array.from({length:9},(_,i)=>(i+1)%9);
const H=new Set(Array.from({length:9},(_,i)=>key(h.map((_,x)=>(x+i)%9))));
let normal=0;for(const [p] of group){
 const z=p.map((_,i)=>p.indexOf(i));if(H.has(key(rot(rot(z,h),p))))normal++;
}if(normal!==27)throw Error("normalizer");
console.log(full.length,normal,full.length**2);
```
