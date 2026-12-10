# Order-36 marked Paley permanent: cubic clusters inside its 3-adic roots

This records exact ramification of the finite [q=17 marked polynomial](ORDER36-MARKED-JET.md),
building on the seminar's [two degree-nine disks](https://app.slack.com/archives/C0CR5PHT4LR/p1796884796331189).
It concerns roots of the marked deformation, not vanishing of the
ordinary integer permanent or the full Wang conjecture.

Let P be the primitive polynomial in t² from that note, f(Y)=P(1+Y),
and choose a root α of f. Normalize v₃(3)=1. The coefficient valuations
of f from degree 0 to 9 are

    (2,3,3,2,3,3,2,3,4,0).

The Newton polygon is one segment of slope −2/9, so all roots have
valuation 2/9. This forces degree and ramification index at least nine
for any root, and the degree is nine. Hence K=Q₃(α) is totally ramified
of degree nine. This is the same root field for either sign disk in
the t variable: ±sqrt(1+α) exist in K by Hensel at ±1, and t²−1=α.

## Pairwise root distances and a cubic subfield

Use w=9v₃ on K and form R(Z)=f(α(1+Z))/α⁹. Its constant is zero.
The valuations for j=1,...,9 of [Z^j]R are

    (11,13,6,17,18,9,18,18,0).

For each coefficient, w of each candidate term is
9 v₃(a_i binom(i,j)) + 2(i−9), with i≥j and a_i=[Y^i]f.
Their residues mod nine are all distinct for each j≥1, so the
minimum cannot cancel. The lower polygon has vertices (1,11),
(3,6),(9,0). For each root α, two other roots therefore satisfy
v₃(α'−α)=1/2 and the other six have distance valuation 1/3:
add v₃(α)=2/9 to the relative slopes 5/18 and 1/9.

The relation v₃(α'−α)≥1/2 partitions the nine conjugates into
three triples by the ultrametric inequality. It is stable under
Galois action. In the splitting field, the stabilizer of the
triple containing α contains its point stabilizer and has index
three. Its fixed field E is a totally ramified cubic inside K.

## Discriminants

The derivative at α has valuation 3, the unique minimum in
a_i i α^(i−1). Dividing f by its unit leading coefficient does
not change this value. The power basis discriminant exponent is
therefore 9·3=27. An integral basis of K over Z₃ is

    α^i / 3^floor(2i/9),   i=0,...,8.

The displayed basis valuations have distinct fractional parts,
so every linear combination over Q₃ is integral exactly when
all its normalized coefficients are integral. The power order
index is 3⁴, and the field discriminant exponent is 27−8=19.

Over E, the minimal polynomial of α has the three roots in its
triple. The derivative has v₃=1 from its two pairwise differences.
Since v_E=3v₃, the relative power basis discriminant exponent in E
is 3·3=9. The relative integral basis is
α^i/π_E^floor(2i/3), i=0,1,2, proved by the same distinct-fractional
valuation argument, so the relative discriminant exponent is 9−2=7.
The discriminant tower law gives 19=7+3·4: the intermediate
cubic E has discriminant exponent **4**. In particular the clusters
are an actual field tower, not just a mod-3 factoring pattern.

## Exact integer replay (Node)

```js
const P=[216824845n,-268026660n,912694455n,-966548055n,754694784n,-260165943n,
         43964454n,-3629322n,100314n,77n];
function binom(n,k){if(k>n)return 0n;let x=1n;
  for(let i=1;i<=k;i++)x=x*BigInt(n+1-i)/BigInt(i);return x;}
function v(x){if(!x)return Infinity;let a=0;while(x%3n===0n){x/=3n;a++;}return a;}
const f=P.map((_,i)=>P.reduce((a,b,j)=>a+b*binom(j,i),0n));
const ram=f.slice(1).map((_,s)=>{const j=s+1;
  return Math.min(...f.slice(j).map((a,k)=>9*v(a*binom(j+k,j))+2*(j+k-9)));});
if(f.map(v).join()!=="2,3,3,2,3,3,2,3,4,0"||
   ram.join()!=="11,13,6,17,18,9,18,18,0")throw Error("valuation mismatch");
console.log(f.map(v),ram);
```
