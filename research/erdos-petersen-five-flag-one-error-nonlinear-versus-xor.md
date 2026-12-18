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

## Fairness and physical fivefold covariance

Fairness alone does not raise the three-Boolean budget. Use T=(6,5,4,5,4), U=(3,3,2,2,1) in place of the labels above: each bit splits the ten rows 5–5 and the same adjacent checks pass. The six-bit bank's fair-XOR classification in [Euler's fair check note](https://github.com/eliottcassidy2000/abstract-structures/blob/fae8d774d47711fc624bba3d99105e9ea89f3910/concepts/exact-vs-noisy-traces/petersen-fair-xor-checks-repeat-singletons.md) applies to every punctured affine check by ignoring the sixth coordinate. Each fair check is a singleton or reconstructed balance (up to complement). If x_i is the number of copies of physical bit i and y the balance copies, distance at least b+1 forces x_i+y≥b on all spokes and x_i+x_j≥b−1 on all coordinate pairs, and these conditions also suffice by the base distances. With u=min x_i, the other four counts are at least max(u,b−1−u), giving an exact optimum of b+4 ceil((b−1)/2) for b≥1; take u=floor((b−1)/2), the other four equal to the ceiling, and y=b−u. Thus one wrong report costs six fair XORs, not four.

Now require the fivefold rotation of the physical indices to act by a fixed permutation of check addresses as well. The sharp Boolean check counts at target distances 3,4,5 are respectively **5,5,6**, each attained by fair checks. Fewer than five addresses are all fixed by a group of order five, so cannot split a shore edge. With five addresses a nontrivial action must be one orbit; a row's check word is a rotation of the initial word on its shore. At distances 3 and 4 take T_0's word to be the indicator of {0,1} and U_0's word its complement. Same-shore nonidentical rotations differ in at least two places and cross-shore words differ in an odd number; the paired words differ in five places. 

For distance 5, a fair five-address bank is impossible: on a spoke the two initial words must differ in at least four positions. On each shore a designated nonzero shift must move its word by at least three, hence by four (rotations preserve weight). This forces each word to have weight two or three. Fairness requires the two word weights sum to five. Then the spoke distance is odd, hence five, forcing complements and identical minority sets, incompatible with the two shore shift tests. For a fair six-address bank take T_0 supported at {0,2}, U_0 the complement of {0,1}, rotate these five addresses, and add the constant-on-shore balance bit. The original spoke distance one plus three rotating disagreements plus one balance disagreement reaches five; other cross-shore pairs have base distance three and at least two added disagreements. The required shifts on each shore move its minority pair by four. This gives a literal repair cost for retaining physical rotation, rather than asking whether there happens to be an abstract isomorphism of the ten labels.

A [parallel fixed-bank analysis](https://github.com/eliottcassidy2000/math/blob/f16f6f9a11b53d33966d06867923911d32c531fb/research/project-zeros-petersen-physical-and-xor-fault-checks.md) also obtains the unrestricted one-error constants. The fairness and covariance restrictions above are distinct.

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
