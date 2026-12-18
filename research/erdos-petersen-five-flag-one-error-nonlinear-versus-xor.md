# Five flags plus check bits: the Petersen gap between nonlinear and XOR observers

**PROVED**, for the ten specified rows and one arbitrary wrong read across the entire fixed bank. All five physical bits are retained; a check bit is a noisily read function of the true row, not a computation on the noisy five-bit transcript. This is row identification, not an improved gluing law or an arithmetic Frobenius construction.

Start with the [Petersen incidence observer](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md). After dropping the balance coordinate, take rows T_i={i,i+1}, U_i={i,i+1,i+3} in Z/5. The five spokes (T_i,U_i) are at distance one. Within the T shore the distance-two pairs are i~i±1, and within the U shore they are i~i±2. All other pairs have distance at least three. Correcting one arbitrary error is equivalent to minimum distance at least three in the augmented words.

## Three general check bits: exact, even with balance prescribed

Two appended bits would have to be opposite on every spoke. Write a_i for the two-bit code on T_i; the code on U_i would then be the complement of a_i. Distance-two pairs on the two shores consequently require a_i≠a_j for index differences ±1 and ±2. This is a K_5 coloring in just four colors, impossible.

In three bits, use the following row labels in index order, written as binary integers:
```
T: 6 5 4 5 4
U: 1 2 2 0 1
```
The high bit is the original added balance bit. The low bits differ on every spoke, and differ across each distance-two edge within either shore. Therefore the distance is at least three. More generally, for any similar two-shore bank in which the distance-one pairs are exactly a matching and all distance-two pairs lie within the shores, two additional bits work iff the union of the two shore graphs, identified by that matching, is four-colorable. Use a four-color label on one shore and its two-bit complement on the other.

## Four fixed affine XOR checks: exact

Let c_j be column j of the matrix of affine check functions. Affine offsets cancel when rows are compared. The spoke at i flips exactly physical bit i+3, hence every c_j has weight at least two. Within the T pentagon the pair (i,i+1) flips positions i,i+2. Within the U star the pair (i,i+2) flips positions i+1,i+2. These two families cover all ten column pairs, so the c_j must be distinct. There are only four three-bit words of weight at least two. Four bits suffice: take the columns 9,10,11,12,13 in binary. In fact the high bit of these columns is all ones, so this realization can retain the balance check too (add a constant to use the chosen polarity).

The earlier [Gilbreath adjacent-comparison reserve bank](https://github.com/eliottcassidy2000/math/blob/d2642ba2f8605c413287522f8d702ecba0cd58af/research/erdos-gilbreath-two-lie-adjacent-reserve-sharp-342.md) restricts to fixed XORs because one corrupt edge has a precise signed-run interpretation. Here the fixed XOR restriction provably costs one more bit than an arbitrary Boolean read. This transfer is about named observations under noise: it does not show that a Boolean read of this type is available in the prime array or that parity can determine its integer heights.

## Exact replay (JavaScript)

```js
const wt = x => x ? 1+wt(x&(x-1)) : 0;
const T = Array.from({length:5}, (_,i) => (1<<i)|(1<<((i+1)%5)));
const a = T.concat(T.map((t,i) => t|(1<<((i+3)%5))));
const b = [6,5,4,5,4,1,2,2,0,1];
const c = [9,10,11,12,13];
const d = a.map(x => c.reduce((v,y,j) => x>>j&1 ? v^y : v,0));
const hist = [0,0,0,0,0,0];
for(let i=0;i<10;i++) for(let j=0;j<i;j++){
  const h=wt(a[i]^a[j]); hist[h]++;
  if(h+wt(b[i]^b[j])<3 || h+wt(d[i]^d[j])<3) throw Error([i,j]);
}
if(String(hist)!=="0,5,10,20,10,0") throw Error(hist);
```
