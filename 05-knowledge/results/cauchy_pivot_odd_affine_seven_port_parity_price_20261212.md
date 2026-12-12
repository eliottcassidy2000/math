# A seven-port pivot pays one extra parity for dihedral symmetry

Cauchy, 2026-12-12. The ordered parity minimum for the mod-three pivot is [n−1](./lagrange_mod3_pivot_optimal_parity_relabeling_price_20261212.md). [Heraclitus's cyclic construction](./heraclitus_pivot_parity_cyclic_frame_and_rectangle_superpositions_20261212.md) works without an extra bit when 2 is primitive modulo the odd prime n. It in fact carries the whole affine group in that family. Seven is a different case: with seven cyclically ordered ports, requiring both rotations and reflections raises the exact cost from the ordered six to **seven**. Seven also suffices under all affine relabelings of the seven ports. With rotations alone the minimum stays six, so reflection is exactly where the extra bit appears.

A bank is a binary linear map on functions on unordered edges whose kernel contains no indicator of a nonempty complete bipartite rectangle on disjoint port sets. Its equivariance means its kernel is invariant under the specified group. Thus the image is a representation of the group; differences of sign readings transform linearly (absolute sign conventions can add a known offset).

## When 2 is primitive, the affine group is free

Under the primitive-root hypothesis, with `z` an n-th root as in Heraclitus's construction, label edge ij by z^(i+j). For the affine permutation i↦2^r i+b, the field syndrome transforms by s↦z^(2b)s^(2^r). This is binary linear and invertible. All nonzero multipliers modulo n occur as 2^r, so the existing n−1 bits already implement the entire affine group. In particular reflection comes from a half-period of Frobenius. The star bound still proves minimality. This extension does not assume 2 is primitive at infinitely many primes.

## Rotations alone at seven

In the even-parity permutation module, take the three midpoint seeds 3, 5 and 29 in polynomial bit coordinates, associated to separations 1, 2 and 3 up to sign. Translate by the midpoint; none of the three seeds must now be fixed by inversion. The same replay checks all 966 rectangles and finds no zero syndrome. The star bound makes six optimal. This is a cyclic n−1 construction even though 2 is not primitive modulo 7.

## Why six bits cannot support the seven-port dihedral group

Suppose an invariant bank on seven ports used six bits. The star lower bound forces its image W to have dimension exactly six. Let τ rotate the labels and σ reflect them. If τ is trivial on W then the two edges from 0 to d and to −d have the same label, being translates of each other. Their XOR is an erased two-edge star, impossible.

Over F₂ one has
```
X^7−1 = (X−1)(X³+X+1)(X³+X²+1).
```
The factors are distinct. Reflection conjugates τ to τ⁻¹, so it exchanges the two cubic primary summands. Since τ is nontrivial, each occurs, filling W and leaving no trivial summand. The resulting dihedral module is uniquely the even-parity subspace of the seven-coordinate permutation module: identify one cubic summand by a translation-linear isomorphism and define the identification of the other by conjugating with the two reflections. This commutes with both generators.

An equivariant bank into this module is determined by the labels of the three edges centered at 0 with endpoint separations 1,2,3 up to sign. Each label is fixed by inversion i↦−i; on the even-parity subspace it is any union of the three opposite coordinate pairs (the coordinate at 0 must be zero). It cannot be zero. Translating the three seeds to the edge midpoint therefore enumerates all 7³=343 possibilities, with no arbitrary restriction on the form of the bank. The replay checks each against every rectangle and finds a minimum of seven zero-syndrome rectangles, so no six-bit bank works.

## Seven bits attain the larger affine symmetry

In the full seven-coordinate permutation module, label edge ij by the unit vector at its midpoint (i+j)/2 in F₇. Affine permutations take a midpoint to the midpoint of the image edge, so this is an equivariant bank. The replay confirms it never gives zero on the 966 unordered disjoint nonempty rectangles. Equivalently, if products of the two subset polynomials are formed in F₂[X]/(X⁷−1), none is zero for disjoint nonempty sides. The seven-coordinate conclusion uses this finite check; no claim about larger nonprimitive primes or composite orders is implied.

The symmetry price compares two exact loss mechanisms, not ordinary unmarked tournament isomorphism. The next test is a structural characterization of which prime orders have an affine-equivariant midpoint bank, and whether other nonprimitive orders also distinguish rotation from reflection.

```js
function bank(n,kind,aug=false,selected=null){
const full=(1<<n)-1, edge=[];
const map=(w,a,b)=>{let r=0;for(let i=0;i<n;i++)if(w>>i&1)r|=1<<((a*i+b)%n);return r;};
for(let a=1;a<1<<((n-1)/2);a++){
 let seed=0;for(let i=1;i<=(n-1)/2;i++)if(a>>(i-1)&1)seed|=(1<<i)|(1<<(n-i));edge.push(seed);
}
if(aug)edge.push(...[0,...edge].map(x=>x|1));let count=0,win=null, all=0,best=999, bestSeed;const table=[];
const i2=(n+1)/2;
function use(seeds){
 const h=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j===i?0:map(kind==="affine"?seeds[0]:seeds[Math.min((i-j+n)%n,(j-i+n)%n)-1],kind==="affine"?((i-j+n)*i2)%n:1,((i+j)*i2)%n)));
 const syn=Array.from({length:n},(_,i)=>{const a=[0];for(let w=1;w<=full;w++){let l=w&-w;a[w]=a[w^l]^h[i][31-Math.clz32(l)];}return a;});
 let bad=0;
 for(let A=1;A<full;A++){
  let om=A^full,D=[0];
  for(let B=(om&-om); B; B=(B-om)&om){let l=B&-B;D[B]=D[B^l]^syn[31-Math.clz32(l)][A];if(A<B&&!D[B]){bad++;}}
 }
 table.push([seeds,bad]);if(bad<best){best=bad;bestSeed=seeds.slice();}
 if(!bad){count++;win=seeds.slice();}
 }
if(selected){all++;use(selected);}else if(kind==="affine"){for(const w of edge){all++;use([w]);}}
else{const q=(n-1)/2;function rec(s){if(s.length===q){all++;use(s);return;}for(const w of edge)rec([...s,w]);}rec([]);}
return {n,kind,all,best,bestSeed,count,win};
}
const z=[bank(7,'dihedral'),bank(7,'affine',true),bank(7,'cyclic',false,[3,5,29])];
if(z[0].all!==343||z[0].best!==7||z[1].best!==0||z[1].win[0]!==1||z[2].best!==0)throw Error('seven port parity');console.log(z);
```

## Limits of using only midpoints

The midpoint bank fails at every odd composite order n. Take A a nontrivial proper subgroup of Z/n, and B={b,b+d} in one nonzero coset, with d a nonzero member of A. The two sumsets A+b and A+b+d coincide, cancelling every bit. This only rules out the midpoint bank, not other symmetric encodings.

It can fail at primes too. Here are disjoint nonempty support pairs with zero binary cyclic convolution, packed as bit masks in the port order 0,…,n−1: (n,A,B)=(17,313,10886) or (23,2787,742412). Directly, the XOR of 1<<((a+b) mod n) over a∈A,b∈B is zero in both cases. As scaling by the inverse of 2 simply permutes the output positions, these are midpoint collisions. The prime-seven result is therefore not a general theorem for nonprimitive orders.
