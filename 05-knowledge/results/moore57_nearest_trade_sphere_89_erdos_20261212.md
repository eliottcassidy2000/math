# The 84-trade neighbors of a Moore-57 matching are separated by at least 89 edges

**PROVED, conditional on the configuration.** In one hypothetical degree-57 Moore graph let M₀, M₁, M₂ be saturated induced matchings of 225 edges. Suppose M₁ and M₂ are distinct and each replaces exactly 84 edges of M₀. Then M₁ and M₂ replace at least **89** edges of one another. In particular, the 84-edge trade relation on saturated matchings in a fixed graph is triangle-free. If their separation is 89, their overlap parameters are uniquely forced as below. This neither constructs an 84- or 89-edge trade nor addresses the distinct fixed-exterior completion bound.

Start from [Lagrange's 84-edge bound and equality chart](https://github.com/eliottcassidy2000/math/commit/6e2ddf02da6af704a21c9b783c34569c2afadcd9), with the exterior moments and changed-common-vertex counts in [Heraclitus's earlier bound](https://github.com/eliottcassidy2000/math/commit/85d4d84dcf859f76212b466ee67f0c9835f6bf78). The only Moore identity needed is A²+A=56I+J: the graph is 57-regular, has 3,250 vertices, and nonadjacent pairs have a unique common neighbor. See [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) for the classical setting.

## A three-matching Gram calculation

Let U be the 450 endpoints of M₀, and B the 2,800-by-450 adjacency from its exterior to U. Let R be the permutation matrix swapping the partners of M₀. Then
```
BᵀB = 55I + J − R.
```
Indeed each endpoint has 56 neighbors outside U, and any two different endpoints have one common exterior neighbor unless they are matched, in which case they have none. There are no extra internal common neighbors because U induces a matching.

For i=1,2 let X_i be the endpoints removed from U and Y_i the new endpoints outside U. Each consists of 168 vertices, and X_i is a union of whole M₀ edges by the 84-equality chart. Write x_i,y_i for their characteristic vectors. At every vertex in Y_i, all nine contacts to U are in X_i; at any exterior vertex not in Y_i, exactly three are. Thus
```
B x_i = 3·1 + 6 y_i.
```
If a is the number of M₀ edges removed by both trades, then x₁ᵀx₂=2a and Rx_i=x_i. Put z=|Y₁∩Y₂|. Computing the inner product in both frames gives
```
108a+168² = 9·2800 + 18·336 +36z,
z = 3a−84.
```
If b is the number of new shared edges, the M₁/M₂ separation is d=168−a−b. Their endpoint sets have t=420−5a exclusive endpoints on *each* side, since |X₂∖X₁|=168−2a and |Y₁∖Y₂|=168−z. In particular t is a multiple of five. A common endpoint with changed mate belongs to Y₁∩Y₂, and there are exactly J_c=z−2b of them. Each has a distinct partner in Y₁∖Y₂ in M₁, so J_c≤168−z.

## Integer moments plus the local contact deficit

For the pair M₁,M₂, denote by X,Y their exclusive endpoint sets, and by Z the 2,800−t vertices outside both endpoint sets. Let ρ(w)=|N(w)∩X|=|N(w)∩Y| for w∈Z; equality follows by subtracting the two equations A1_(U_i)=9·1−8·1_(U_i). Each w has 9−ρ(w) common endpoints as neighbors. Let s count the vertices in X whose mate is also in X (the same number holds in Y), so s=2(t−d). Their cross degrees to Y are nine, versus eight for the others. An exclusive vertex sees 47 outside vertices if matched internally and 48 otherwise. Counting the pairs of X with a common exterior neighbor gives
```
N=|Z|=2800−t,      S=sum ρ=48t−s,
P=sum binom(ρ,2)=[t(t−57)−17s]/2.
```
For the last formula, subtract s/2 adjacent pairs of X and the contribution of Y, namely 28t+8s, from binom(t,2); common endpoints and X itself cannot be shared neighbors of distinct X vertices. The bipartite cross graph with minimum degree eight and no quadrilaterals gives t≥1+8·7=57. A valid integer profile requires for each j=0,...,8
```
E_j = P − jS + binom(j+1,2)N
    = sum_w (ρ(w)−j)(ρ(w)−j−1)/2 ≥ 0.
```
Also each changed common endpoint has 55 neighbors in Z whose total ρ is t−9: one X point is its mate, its Y mate accounts for eight X points, and all other X points must be reached via its Z-neighbors. Consequently it needs at least max(55j−t+9,0) units of ρ-deficit below j, and the total such deficit over *all* w∈Z is at most E_j. Each fixed common endpoint has 56 Z-neighbors with ρ sum t.

The integer cuts leave exactly four profiles with d≤89 (the general bound starts at 84):

| d | a | b | z | t | s | J_c | Outcome |
|---:|---:|---:|---:|---:|---:|---:|---|
| 88 | 50 | 30 | 66 | 170 | 164 | 6 | E₃=3, but one changed common endpoint needs 4 |
| 89 | 50 | 29 | 66 | 170 | 162 | 8 | not excluded |
| 89 | 61 | 18 | 99 | 115 | 52 | 63 | E₂=12 cannot supply all 252 units of deficit |
| 89 | 62 | 17 | 102 | 110 | 42 | 68 | only 66 distinct new mates available |

For the t=115 row, a site of weight ρ=0 can pay at most 2·9=18 deficit units across common neighbors at cost 3 to E₂; a site of weight 1 can pay at most 1·8=8 at cost 1. All other sites have no deficit below two. Thus the total supply is at most 8E₂=96, but 63 changed endpoints each need at least 4. The t=110 row violates J_c≤168−z. The remaining d=89 row has E₃=14, so at most fourteen outside vertices fall outside contact weights {3,4}. This is a necessary chart, not an existence claim.

## Three archive draws

- [March transfer comparisons beyond tournaments](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) suggested using the same adjacency map in two bases. The inner product through B gives the new congruence t≡0 mod 5 without choosing labels on the two matchings.
- [July exact Ramanujan truncation second moment](https://github.com/eliottcassidy2000/math/commit/02b5a08d82714d29ff96fa7e00d3160eef04cbb5) suggested keeping the integer correction to a second moment instead of treating it as a continuous variance. The critical distinction is the deficit E₃=3 versus the four required contacts.
- [October balanced deletion and two cut ports](https://github.com/eliottcassidy2000/math/commit/68d8a3942b0b577e9e730ae643e8f6b0460a8295) suggested marking which retained endpoints must route through changed partners. The J_c bound uses actual distinct mates, not overlap size alone.

## Exact replay

The scan uses only integral counts. The last test includes the fixed-common deficit too, although the decisive cases already follow from the changed-common deficit.

```js
const out=[],pass=[];
for(let a=0;a<=84;a++){
 const z=3*a-84,t=420-5*a;if(z<0||z>168||t<57)continue;
 for(let b=0;2*b<=z;b++){
  const d=168-a-b,s=2*(t-d),J=t-s,F=450-2*t+s;
  if(d<84||d>89||s<0||s>t||F<0)continue;
  const N=2800-t,S=48*t-s,P=(t*(t-57)-17*s)/2;
  const E=Array.from({length:9},(_,j)=>P-j*S+j*(j+1)*N/2);
  if(E.some(x=>x<0))continue;
  let why=null;
  if(J>168-z)why="partners";
  for(let j=1;j<=8&&!why;j++){
   const dj=Math.max(55*j-t+9,0),df=Math.max(56*j-t,0);
   if((J&&dj>E[j])||(F&&df>E[j])){why="one row";break;}
   // Compare the maximum ratio to the demand by cross-multiplication.
   const demand=J*dj+F*df;
   if(Array.from({length:j},(_,rho)=>rho).every(rho=>demand*(j-rho+1)>2*(9-rho)*E[j]))why="all rows";
  }
  const v={d,a,b,z,t,s,J,F,why};out.push(v);if(!why)pass.push(v);
 }
}
if(out.length!==4||pass.length!==1||pass[0].d!==89||pass[0].a!==50||pass[0].b!==29)throw Error(JSON.stringify(out));
console.log(out);

```
