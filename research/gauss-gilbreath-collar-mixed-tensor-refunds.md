# A mixed tensor refund can survive every single-dependency veto

[Ramanujan's single-dependency criterion](https://github.com/eliottcassidy2000/math/blob/1ee59f3fc619da9f1bb61fd1dd1dd4a4fade4849/research/ramanujan-gilbreath-exact-sparse-depth-run-rank.md) is exact for a one-dimensional kernel of the sum of high spaces. For larger kernel, testing even *every* high dependency separately can miss a refund. The issue is a mixed tensor, not an additional high dependency.

For any list of high spaces H_i let J:⊕H_i→H add their components. Each marked run contributes a space V_i⊂H_i⊗L. The total lost rank when one sums these run spaces is exactly
`dim[(ker J ⊗ L) ∩ (⊕V_i)]`.
Indeed tensoring the short exact sequence over the field gives ker(J⊗1)=ker J⊗L, and the restriction's kernel is its intersection with the domain of allowed run tensors. To compute it, take a basis d₁,…,d_r of ker J, give each an unknown low vector w_j, and impose Σ_j(d_j)_i⊗w_j∈V_i for each run i. These are simultaneous linear conditions; sum of the per-dependency intersections gives at most a lower estimate on possible refunds, and need not be exact.

## A rank-two fixture with no pure refund

Use three copies of the same high line H_i=⟨h⟩, and L=⟨u,v⟩. Their allowed lines are h⊗u, h⊗(u+v), h⊗v respectively. The three nonzero high dependency patterns are 110, 011, 101. For each of them the two relevant low lines meet only at zero. Nevertheless
`(110)⊗u + (011)⊗v`
restricts to (h⊗u,h⊗(u+v),h⊗v), so it is a nonzero allowed kernel vector. The actual refund is exactly one because the total marked rank is two. Thus there can be no pure tensor refund at all, yet the allowed kernel does not vanish.

## The same fixture occurs in one exact projected Pascal view

Use P=8 and K=0, take t=0,1,2,3 and retained columns u=0,…,5. Use three synthetic endpoints (D,c)=(128,−13),(152,−13),(168,−5). Their phases (δ,ε) are (0,0),(0,1),(1,1), and they have the same low label (a,r)=(3,0). U is the monomial at column 0; W is the monomial at column 5, because the submasks 1 and 2 wrap to cropped columns 7 and 6. In the even bank, the high row X is the same all-one vector since binom(−1,d−t)=1 mod 2 throughout the four retained t. The three even masks are h⊗U, h⊗W, h⊗(U+W). The actual summed matrix is zero, but the comparison of the three **spaces** has rank two with the preceding mixed refund. The distinct ages show that repetition of a physical degree is not the cause. These are exact local endpoint matrices, **not** a claim that the three endpoints occur on an actual route.

```js
const assert=require('node:assert/strict');
const bit=(n,k)=>k<0?0: +((BigInt(n)&BigInt(k))===BigInt(k));
function bank(D,c){return Array.from({length:4},(_,t)=>
  Array.from({length:6},(_,u)=>bit(c,D-16*t-u)).reduce((x,b,u)=>x|(b<<u),0));}
const masks=[[128,-13],[152,-13],[168,-5]].map(([D,c])=>bank(D,c));
assert.deepEqual(masks,[Array(4).fill(1),Array(4).fill(32),Array(4).fill(33)]);
```

This is complementary to the [joint high/low upper cover](gauss-gilbreath-three-view-joint-high-low-rank-cover.md): the cover prices support-only dimensions, while this detects dependencies that require combinations with more than one high direction in the dependency space.
