# Most square-sum path edges cannot be short Collatz joins

A continuation of [the signed single-step cap census](./first-25-chord-cap-square-sum-signed-collatz-density.md) and [the literal 144/1440 first joins](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md). A shortcut is n↦n/2 on the even branch or n↦(3n+s)/2 on the odd branch, with s=+1 or −1 fixed per arm. A join between endpoints x,y means their two shortcut trajectories reach the same integer, possibly with one arm of length zero. The two signs can be chosen independently. Count the **total** two-arm length j+k. This includes direct steps and same-rail first joins, but does not identify arbitrary paths passing through congruent rather than equal sites.

## Logarithmic obstruction

For any radius R, the number of square-sum edges in the full chorded octant, or its cap, with a join of total length at most L is at most
```
4 floor(2^(1/4) sqrt(R)) · (L·2^(L+1)+1).
```
On the board 1,...,N, replace the first floor by floor(sqrt(2N)). In particular, for any fixed ε>0, in *any* Hamilton path of the square-sum graph on 1,...,N, all but O_ε(N^(1−ε)log N) of the edges have no such join of total length at most (1/2−ε)log₂ N. The cap itself has Θ(R^(3/2)) edges by the prior result, so at that same length scale an even smaller fraction of the cap is covered.

Proof: fix the two signs and parity words of lengths j,k. The compositions are positive-slope affine maps a x+b and c y+d. Their meeting is one linear equation. On the square-sum line x+y=m² it determines at most one endpoint pair, since a+c>0. This holds even before imposing parity consistency or integrality, so no spurious residue intersection can spoil the upper bound. For each total n=j+k there are n+1 length splits and at most 2^n word pairs. The exact sum through L is L·2^(L+1)+1. There are four choices of signs. Finally x+y≤√2 R in the wedge by Cauchy–Schwarz, or x+y≤2N on the board. This proves the bounds including possible multiple descriptions of one edge. It does not provide or rule out Hamilton paths, and gives no bound when unrestricted join lengths are allowed.

## Exact two-arm census on the 144 and 1440 caps

Following the prior cap definition, order x>y>0, require x²+y²≤R² and Sx+(R−S)y≥SR with S=floor(R/√2). The counts below are cumulative and include even endpoints.

| total shortcut length at most | 4 | 8 | 12 | 16 | 20 | 24 | 32 | 40 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| R=144, out of 36 | 2 | 5 | 18 | 25 | 32 | 33 | 34 | 34 |
| R=1440, out of 977 | 4 | 22 | 55 | 135 | 277 | 397 | 656 | 819 |

The first radius-144 join uses (118,78), square total 196, with plus arms meeting at 59 after one and two shortcuts. The earlier unique odd-to-odd marked edge at radius 1440, (1283,481), still appears at length three. The shortest edge there is instead (1106,830), square total 1936, and takes two plus shortcuts (allowing an even endpoint).

```js
function trail(x,s,L){let m=new Map();for(let j=0;j<=L;j++){
 if(m.has(x))break;m.set(x,j);x=x%2?(3*x+s)/2:x/2;
}return m}
for(const R of [144,1440]){
 const S=Math.floor(R/Math.sqrt(2)),E=[];
 for(let t=2;t**4<=2*R*R;t++)for(let y=1;y<t*t/2;y++){
  const x=t*t-y;if(x*x+y*y<=R*R&&S*x+(R-S)*y>=S*R)E.push([x,y]);
 }
 const mins=E.map(([x,y])=>{
  let m=Infinity;
  for(const s of [-1,1])for(const w of [-1,1]){
   const A=trail(x,s,40),B=trail(y,w,40);
   for(const [z,j] of A)if(B.has(z))m=Math.min(m,j+B.get(z));
  }return m;
 });
 console.log(R,E.length,[4,8,12,16,20,24,32,40].map(L=>mins.filter(m=>m<=L).length));
}
```

Three useful differences in readout: the [Gilbreath early-cut certificate](./gilbreath-reserve-short-certificates-exact-one-lie.md) counts surviving cells, the [norm-57 Farey test](./hexagonal-square-sum-fixed-ray-pell-four-orbits-at-57.md) requires an actual determinant-one pair, and the [Gaussian staircase formula](./gauss-circle-chord-wedge-chan-pak-switching.md) distinguishes the angle/chord from its signed determinant. Here the decisive extra mark is exact equality of two affine endpoints.
