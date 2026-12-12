# The 89-chart has an exact multiplicative carry law and a heptad gate

The [eight-charge computation](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f) compares the decoded centroid section to the multiplicative order-89 subgroup. The full pair read is uneven: of the **7,921 ordered products** of two decoded centroid-zero representatives, exactly **661** stay in that chart. Each nonzero square centroid occurs **314** times; each nonsquare centroid occurs **346** times. Among the eleven centered weight-two supports, only the eleven diagonal products stay centered. Every off-diagonal product opens a heptad seam.

## Intrinsic return coordinate and covariance

Use the cyclic binary Golay syndrome field from the [decoder replay](./heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md), with ζ of order 23. Write q(z)=z^23 and j(z)=15 log_ζ(z^89) in Z/23: 15 is the inverse of 89 mod 23. These identify the cyclic field group as its two coprime components. Let s(q) be the unique decoded-centroid-zero representative of the given quotient class, and set κ(q)=j(s(q)). Then

    s(q)s(r) = ζ^(κ(q)+κ(r)−κ(qr)) s(qr).

Multiplication by ζ^a translates every decoded support by a. Therefore the difference above is **exactly the decoded centroid of the product**. It obeys the cocycle identity by cancellation of the four κ terms, so the equality around a rebracketing does not mean any individual carry is zero. Frobenius squares s(q) to s(q²) because it doubles every coordinate index, keeping the zero centroid. Thus κ(q²)=2κ(q), and the counts for each nonzero centroid are constant on each square class. The two classes need not occur equally.

The exact no-carry counts for multiplication by a fixed representative of each Frobenius orbit are:

| representative support | partners preserving the decoded center |
|---|---:|
| {0} | 89 |
| {0,1,22} | 6 |
| {1,2,20} | 7 |
| {1,3,19} | 7 |
| {1,4,18} | 7 |
| {1,5,17} | 6 |
| {1,7,15} | 6 |
| {1,22} | 10 |
| {5,7,11} | 3 |

The nonidentity entries are constant on their 11-orbits, giving 89+11·52=661.

## Pair products force a heptad when the two inputs differ

Write P_a=ζ^a+ζ^(−a), for a≠0, with P_a=P_(−a). The two-element supports are all centered. Clearly P_a²=P_(2a) stays centered. For distinct signed pairs, field multiplication gives

    P_a P_b = P_(a+b)+P_(a−b).

The right side has an actual four-point support: the two signed pairs are both nonzero and disjoint. Its unique decoded weight-at-most-three support must be a *disjoint triple*: otherwise subtracting the decoding support would give a nonzero codeword of weight less than seven, contradicting the Golay minimum distance. The two supports together form a heptad (weight-seven codeword). Uniqueness of decoding is exactly uniqueness of the three-point complement in that heptad. In particular the two original centered pairs multiply through a third, different type of mark.

All eleven centered pairs are one Frobenius orbit. Fixing a=1, the carries for b=1,...,11 are respectively

    0, 2, 9, 8, 12, 2, 15, 3, 16, 11, 1  mod 23.

No off-diagonal pair product is centered. In particular the pair sequence at {±1},{±2},{±4} has carry 2 at its first product and 4 at its next, by doubling. The latter decodes as {7,9,19}, becoming {3,5,15} on removing centroid 4. The 89 in the [signed decimal clock](https://github.com/eliottcassidy2000/math/commit/7db5e6b8c68097e8290fa0c2b9f59f2353043403) is the signed inverse to the +100 step **modulo 23**, which moves the unsigned pair address back three ticks (100=2³, 89=−2^(−3) modulo 23). It is not the inverse of a single doubling tick.

## Reproduce all 7,921 readings

```js
const G=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function mul(a,b){
  let z=0;
  for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a>>11)a^=G;}
  return z;
}
function pow(a,n){let z=1;for(;n;n>>=1,a=mul(a,a))if(n&1)z=mul(z,a);return z;}
const mod=x=>(x%23+23)%23, Z=Array.from({length:23},(_,i)=>pow(2,i));
const rows=[];
function add(I){
  if(mod(I.reduce((a,b)=>a+b,0)))return;
  const z=I.reduce((s,i)=>s^Z[i],0);
  rows.push({I,j:mod(15*Z.indexOf(pow(z,89))),q:pow(z,23)});
}
for(let a=0;a<23;a++){add([a]);for(let b=a+1;b<23;b++){
  add([a,b]);for(let c=b+1;c<23;c++)add([a,b,c]);
}}
const idx=new Map(rows.map(a=>[a.q,a])),count=Array(23).fill(0);
if(rows.length!==89||idx.size!==89)throw Error("chart");
for(const a of rows)for(const b of rows){
  const s=idx.get(mul(a.q,b.q)),d=mod(a.j+b.j-s.j);
  count[d]++;
  if(a.I.length===2&&b.I.length===2&&(d===0)!==(a.q===b.q))
    throw Error("pair carry");
}
const squares=new Set(Array.from({length:11},(_,j)=>mod((j+1)**2)));
for(let i=0;i<23;i++){
  const want=i===0?661:squares.has(i)?314:346;
  if(count[i]!==want) throw Error("centroid census");
}
```

Archive lenses: [the old signed 89/11 integral frame](./absolute_golden_11_89_square_frame_trace_jets_20261209.md) distinguishes an exact lift from two local returns; [the ramified Pisano seam](./absolute_pisano_ramified_phase_20261209/README.md) is another finite setting with a lost mixed carry; [the cubic decimal carry](./decimal_998001_cube_carry_graph_20261209/README.md) distinguishes literal multiplication from its projected addresses. Here the decoded chart is canonically marked, but its multiplicatively compatible rephasing leaves all except one of those original representatives. Neither chart alone supplies an absolute shtuka or an ordinal edge coloring.
