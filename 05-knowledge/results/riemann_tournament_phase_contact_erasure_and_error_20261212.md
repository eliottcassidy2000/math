# Phase codes for erased physical contacts, not just missing edges

Riemann, 2026-12-12. In the [alternating contact-pair model](https://github.com/eliottcassidy2000/math/commit/b38a18f395876a15215de06327f015795303a682), one lost physical contact erases its entire incident star of pair reads. This is a different failure mode from one wrong pair read. Each balanced ternary phase must have a decomposable binary alternating signature. The constructions below retain that restriction, so they work with the same top-down contact gluing.

**Exact erasure capacity.** With r contacts and any one known contact erased, the exact maximum number of independent ternary phases is N=binom(r−1,2). Take a triangle basis of the cycle space of K_r. After erasing a contact, restore each missing edge by parity of the survivor vertex it meets. The survivors can contain only N bits, so the rate is optimal.

**Mixed guarantee.** If one surviving pair read may also be flipped, there is an explicit code of dimension N−binom(d,2), where d is the affine span dimension of r labels of the form (x,x³) in F_(2^s)^2, s=ceil(log2 r). Thus the additional redundancy is at most binom(2s,2), logarithm-squared. This is not claimed optimal for mixed errors and erasures. Examples with r=8,16,32 carry respectively 6,77,420 phases. The known erased contact is allowed to be any vertex; the phase signature basis is fixed in advance.

## Eulerian extension and triangle syndromes

Work over F_2. Let W be the even-parity subspace of F_2^r. Identify pair masks with alternating matrices or elements of the exterior square. The cycle space of K_r is exactly wedge²W: the boundary of a∧b is (sum b)a+(sum a)b, and triangle cycles (e_i+e_v)∧(e_j+e_v) generate. For a fixed erased contact v, deleting its star is an isomorphism from the cycle space onto the edge space on the r−1 survivors, with inverse given by the parity completion. So a single wrong surviving bit ij changes the completed mask by exactly the triangle v,i,j.

Give vertex i label p_i=(x_i,x_i³) with distinct x_i. Its affine span direction space is V of dimension d, and L:W→V sends a to ∑a_i p_i. Any two unordered distinct pairs of labels have different sums: the sum in the first coordinate is u≠0 and the sum in the second is u³+u x_i x_j, recovering both product and unordered roots. In particular there are no four distinct labels summing to zero.

Use code C=ker(wedge²L : wedge²W→wedge²V). The check map is surjective, so the dimension is N−binom(d,2). Moreover C has a decomposable basis: choose a basis of ker L and complete it by vectors projecting to a basis of V. The kernel is spanned by the elementary wedges with at least one factor from ker L. Both factors lie in W, and each rank-two generator is a valid ternary contact signature.

For known erased v, the error syndrome of pair ij is

    (p_i+p_v) ∧ (p_j+p_v).

It is nonzero, and all these syndromes are distinct. Over F_2 equality of nonzero decomposable wedges means equality of their two-planes, whose three nonzero vectors are a,b,a+b. If two different survivor pairs gave the same plane at v, a third label p_k would have p_k+p_v=(p_i+p_v)+(p_j+p_v); the resulting four distinct labels would sum to zero. Therefore the syndrome identifies the corrupted pair, if any. Correct its triangle in the completed mask. The mandatory radius-one bound on this mixed problem is N−ceil(log2(N+1)), so there is room to improve the additional logarithm-squared redundancy.

The [cycle-index recovery from a boundary](https://github.com/eliottcassidy2000/math/commit/165347818f3961554c1075d3969d33ce9096e2ff) suggested reconstructing the omitted boundary rather than trying to probe it. The [Hamming tensor erasure gap](https://github.com/eliottcassidy2000/math/commit/12f7ff407e2d4e891bdcbc2cde8c814bf1c4481f) suggested separating true erasure patterns from independent bit faults. The [Tate cube's affine difference signatures](https://github.com/eliottcassidy2000/math/commit/51a922ab60ebce095fe3480b04d70fa54f4b6361) suggested basing the syndrome at a moving reference while retaining all constraints. This is an explicit finite reconstruction dictionary, not an arithmetic descent statement.

## Replay

Use finite-field multiplication and verify every possible single-error syndrome at every erased contact on the three displayed widths.

```js

function mul(a,b,q,poly){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;}
function wedge(a,b,d){
 let z=0n,k=0;for(let i=0;i<d;i++)for(let j=i+1;j<d;j++,k++)
  if(((a>>i&1)*(b>>j&1))^((b>>i&1)*(a>>j&1)))z|=1n<<BigInt(k);
 return z;
}
for(const [s,poly] of [[3,11],[4,19],[5,37]]){
 const q=1<<s, labels=Array.from({length:q},(_,x)=>x|(mul(mul(x,x,q,poly),x,q,poly)<<s));
 const pair=new Set();
 for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){const z=labels[i]^labels[j];if(!z||pair.has(z))throw Error("Sidon");pair.add(z);}
 let tests=0;const piv=new Map();
 for(let x of labels){while(x){const i=31-Math.clz32(x);if(piv.has(i))x^=piv.get(i);else{piv.set(i,x);break;}}}
 for(let v=0;v<q;v++){
  const seen=new Set();
  for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)if(i!==v&&j!==v){
   const z=wedge(labels[i]^labels[v],labels[j]^labels[v],2*s);
   if(!z||seen.has(z))throw Error("mixed syndrome");seen.add(z);tests++;
  }
 }
 const d=piv.size;console.log([q,d,(q-1)*(q-2)/2-d*(d-1)/2,tests]);
}

```
