# Sixth-moment branch averaging: 1764 depth-six positive ties

Conditional on existence of the degree-57 Moore graph, the far endpoint needs at most **1764 positive ties at depth six**, 34 above the unrestricted optimum. This extends the [five-cycle moment](./erdos-moore-fifth-moment-1789-depth-six-ties.md) and [complementary pin count](./nemenyi-moore-five-shore-pentagon-moment-1789-ties.md). The wrinkle for the sixth moment is that a hexagon can repeat a branch on opposite vertices. Count those repeats before random sampling.

## Sixth moment with repeated branches

Use all 57 outer branches of 56 leaves each. The full leaf adjacency has eigenvalues 56 (1), −1 (56), 7 (1672), −8 (1463), as in the fifth-moment proof. The full number of hexagons is
     
    C6 = [tr A_leaf^6 − 3192(5·56³−6·56²+2·56)]/12
       = 2,389,839,760.

In a d-regular graph of girth at least five, every non-hexagon closed walk of length six reduces by immediate reversals to the empty walk. The five Dyck paths of length six give 5d³−6d²+2d such walks per vertex. Within a hexagon a branch can occur twice only on opposite vertices, because same-branch leaves are nonadjacent and already share their center. Let t∈{0,1,2,3} count the repeated branches on a hexagon. Then

    sum t = 57 binom(56,2) binom(56,2) = 135,181,200,
    sum binom(t,2) = 57 binom(56,2) · 56/2 = 2,457,840.

For the first identity fix an unordered pair x,y in the same branch i. For every other branch j the first step out of x is forced by the matching; its endpoint has a unique common neighbor with y in the leaf graph, neither in i nor j. This gives all 56 three-edge paths. Any two are internally disjoint (otherwise two length-two paths would share endpoints), yielding one hexagon per pair of paths. For the second identity mark a second repeated branch j. Exactly one three-edge path uses j at the first intermediate position and exactly one uses j at the last position (reverse x,y). They are distinct since two vertices in j do not have an edge. This counts each unordered pair of repeated branches twice. Finally the number of t=3 cycles is at most (sum binom(t,2))/3.

Take 17 branches uniformly and let p_j=(17)_j/(57)_j. A hexagon with t repeats survives with probability p_(6−t). Newton expansion gives the following upper bound on the mean hexagon count:

    p6 C6 + (p5−p6) sum t + (p4−2p5+p6) sum binom(t,2)
        + (p3−3p4+3p5−p6) (sum binom(t,2))/3.

The coefficient in the last term is nonnegative: by inclusion–exclusion it is the probability to include three designated branches and exclude three other designated branches. For the fifth moment the original five-cycle sampling is exact.

## Only 18 complementary modes

On the selected 17-shore bank, remove the branch-constant eigenvalues 16 (1) and −1 (16). Let M be the adjacency on the remaining branch-zero space. Use q(x)=10x³−15x²−236x+209. All eigenvalues contribute nonnegatively to tr q(M)^2. The constant traces through degree four are given by girth, the fifth by exact sampling, and the upper sixth moment above is used only with positive leading coefficient. With the common denominator (57)_6 the bound is

    E[tr q(M)^2]/q(−8)^2 ≤ 7735820796020116800 / 414494868263636160 < 19.

Thus some bank of 17 untouched shores has at most 18 copies of −8. These are precisely the ambient −8 modes supported on its leaves with zero branch sums: a branch-zero vector achieving the ambient minimum Rayleigh quotient must extend to a genuine eigenvector. Let W be the full 3135-dimensional branch-zero space, split into untouched U and its complementary 40-shore coordinate space T. The ambient +7 space in W has dimension 1672. Orthogonality gives

    dim(E_+ intersect T) = 1672 − dim U + dim(E_- intersect U)
                          ≤ 1672 − 935 + 18 = 755.

Hence only 755 pins are needed in the 2240 leaves of the selected pruning bank. The missing modes measured here are exactly that intersection: a vector in the kernel of the −8 projection supported on those leaves has sum zero by the root equation and then zero sums on every branch by the center equations.

## Fit every pin with one untouched child

Use the [reparenting and cut checks](./nemenyi-moore-39-shore-spectral-matching-1826-ties.md), reserving one entire untouched shore. There are 16 usable child shores. For a set of w pins, the centered bipartite norm is at most 15/2 by ambient spectral restriction; division of the squared sum by the squared norm gives neighborhood size at least

    16² w / [225/4 + (40·16−225/4) w/2240].

This is at least w through w≤1789760/2335, which covers all 755 pins. The matching leaves the reserve shore intact and all cited cut arguments apply verbatim: each reparented pin-cut contains one untouched leaf; center cuts are tested at the reserved center, or another untouched center for the reserve itself. The resulting tree has at most 3249−2240+755=1764 edges. Its rational nonzero cut flow weights the mass-63 relations, so the one-share padding at denominator 64 certifies the full rank with positive ties and no midpoints.

## Integer moment replay

```js
const b=17n,d=b-1n,n=56n*b;
const fall=(s,k)=>{let r=1n;for(let i=0n;i<k;i++)r*=s-i;return r};
const den=fall(57n,6n),P=k=>fall(b,BigInt(k))*(den/fall(57n,BigInt(k)));
const C6=2389839760n,T1=135181200n,T2=2457840n;
const e=C6*P(6)+T1*(P(5)-P(6))+T2*(P(4)-2n*P(5)+P(6))
       +T2/3n*(P(3)-3n*P(4)+3n*P(5)-P(6));
const raw=[n*den,0n,n*d*den,0n,n*d*(2n*d-1n)*den,530893440n*P(5),
           n*(5n*d**3n-6n*d**2n+2n*d)*den+12n*e];
const M=raw.map((x,i)=>x-(d**BigInt(i)+(b-1n)*(-1n)**BigInt(i))*den);
const q=[209n,-236n,-15n,10n];
let num=0n;
for(let i=0;i<4;i++)for(let j=0;j<4;j++)num+=q[i]*q[j]*M[i+j];
const v=q.reduce((a,x,i)=>a+x*(-8n)**BigInt(i),0n);
if(num/(v*v*den)!==18n)throw Error("pin ceiling");
```
