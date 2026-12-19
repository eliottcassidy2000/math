# Sparse graphs already force exponentially larger split hulls

Use the [marked line arrangement](https://github.com/eliottcassidy2000/math/blob/52b3397bd33f8e65409c07d35f16a60be5f00bf4/research/gauss-absolute-shtuka-flag-split-cover-hull-matroid.md) of edge lines span(e_u−e_v), in the rank-(n−1) zero-sum space of a connected simple graph G. The minimum cover costs |E| and the sum-preserving split hull costs the number of graphic matroid hyperplanes. These are exactly the unordered bipartitions into two nonempty *connected induced* vertex sets (bonds): the hyperplane flat contains all internal edges of the two connected components. Directions on the marked arcs do not enter this count.

## Exact two-terminal recursion

For a connected two-terminal graph with distinct poles s,t, keep three counts:

- A counts colorings with s red and t blue and both color classes connected.
- B counts colorings with both poles red, blue nonempty, and both color classes connected.
- C counts colorings with blue nonempty and connected, both poles red, and red split into exactly two connected components with one pole each.

The hull dimension is A+B. On a single edge the triple is (1,0,0). For a series junction at a new shared pole u, the rule is
```
A = A1 + A2,
B = B1 + B2,
C = C1 + C2 + A1*A2.
```
For A the side not containing u cannot occupy both component graphs: the component whose outer pole agrees with u must be monochromatic. For B with u red, blue is confined to a single component and red inside it must be connected. For C with u red use a C split in the component containing the blue class. For C with u blue, the two component colorings separate poles, both blue parts meet at u, and the red parts stay disconnected. These cases are disjoint and exhaustive.

For a parallel junction of r≥2 internally disjoint connected components sharing both poles, the rule is
```
A = product_i A_i,
B = sum_i (B_i + C_i),
C = 0.
```
An opposite-color pole pair ties each color internally, so the separated choices multiply. If both poles are red, blue must lie in one component. Every other component supplies an all-red path between the poles, so the exceptional component's red pieces need only attach to a pole; either B or C works. A split red output is impossible. The two rules give a linear-size exact arithmetic recursion on a series–parallel expression; the integer counts can of course have linearly many bits.

## Cycles, square grids' bipartite model, and Petersen

One path of length l has (A,B,C)=(l,0,binom(l,2)). Consequently r parallel internally disjoint paths of lengths l_i (r≥2) have hull dimension product_i l_i + sum_i binom(l_i,2). In particular:

- A simple cycle C_n, including the odd degree-two Moore family when girth and diameter are matched, costs n in the cover and binom(n,2) in the hull.
- On K_(2,b), the b paths all have length two. The ambient rail has rank b+1, the cover uses only 2b, and the hull uses **2^b+b**. The exponential separation therefore already occurs in a sparse series–parallel graph, not just the complete tournament.
- More generally K_(a,b) for a,b≥2 has hull (a+b)+(2^a−2)(2^b−2)/2: either a singleton shore, or each shore must meet both color classes. Thus K_(3,3) costs 9 in the cover and 24 in the hull.
- The Petersen graph costs 15 in the cover and **191** in the hull. The bond counts grouped by the smaller shore size 1 through 5 are 10,15,30,70,66. The equal-size split is counted once by fixing vertex zero on the marked shore.

The Petersen count is exhaustively checked by the following small replay. The contrast between 15 arc lines and 191 cut coordinates concerns the ordinary split repair; it is not a new degree-57 or arithmetic result.

```js
function counts(n,E){
 const a=Array(n).fill(0);for(const [i,j] of E){a[i]|=1<<j;a[j]|=1<<i}
 const N=(1<<n)-1,z=Array(Math.floor(n/2)+1).fill(0);
 function connected(m){let f=m&-m,v=0;while(f){v|=f;let u=0;
  for(let i=0;i<n;i++)if(f>>i&1)u|=a[i];f=u&m&~v;}return m===v;}
 for(let m=1;m<N;m+=2)if(connected(m)&&connected(N^m)){
  let t=0,b=m;while(b){b&=b-1;t++}z[Math.min(t,n-t)]++;}
 return z;
}
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if(!(V[i]&V[j]))E.push([i,j]);
if(E.length!==15||counts(10,E).join()!=="0,10,15,30,70,66")throw Error("Petersen");
```
