# Every tile count n≥42 admits a perfect integer Mondrian square

**Theorem.** For every integer n≥42 there is an integer-sided square tiled by exactly n pairwise noncongruent, equal-area, axis-parallel rectangles with integer coordinates. Starting from the [certified 42-tile square](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean), repeat a single-strip suspension with transposition. This is a constructive count theorem; neither the least possible tile count nor the least grid size for each count is claimed. The classical [real-sided decompositions](https://arxiv.org/abs/2007.09643) do not by themselves certify an integer coordinate grid.

## One-tile suspension

From a unit square with m tiles and no full-height tile, form a new unit square with a full-width strip of height 1/(m+1). Transpose the old square, compress its vertical axis by m/(m+1), and put it above the strip. Every tile then has area 1/(m+1). Inherited height from a previous height h is
```
h' = 1/[(m+1)h].
```
This is injective. Each old height lies in [1/m,1), using area and old width ≤1. Thus all inherited heights are in (1/(m+1),m/(m+1)], distinct from the new strip and all less than one. The no-full-height property is maintained, even though the new strip is full width. This is why transposition is important. Rational coordinates persist. More concretely if the old integer grid has side D, the next can use side (m+1)D, with the top copy scaled by m+1 in one coordinate and m in the other. Hence n!D/42! is an explicit sufficient side starting from the 42-grid of side D.

## All-depth congruence proof

An equal-area pair with distinct heights h_i,h_j can only collide after swapping sides. At stage m that happens exactly when S=m h_i h_j=1. The transformation on inherited pairs is
```
S' = F(m)/S,  F(m)=m/(m+1).
```
The moving-band invariant from the [three-tile closure](https://github.com/eliottcassidy2000/math/blob/c11300ae133bc1e5d2b514e1c48814525500190a/research/mondrian-infinite-three-tile-closure-ladder.md) now simplifies: if S>1, then S'<F(m)<F(m+1); if S<F(m), then S'>1. A pair outside [F(m),1] stays outside forever. At its birth, a pair involving the new strip has S'=h_i'≤F(m)<F(m+1). Thus no newly created pair ever enters the exceptional band. Only original pairs in it need a finite audit.

## Seed audit

The [dimension extraction](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) gives the 42 normalized heights below, with common denominator 2257920. Three original pairs start in the band. All exit, at counts 54, 155, and 229, without ever hitting either endpoint. Hitting the upper endpoint would collide immediately; hitting the lower endpoint would collide one step later. The code audits these exact rational endpoints, distinct oriented heights, and seed noncongruence. The induction covers everything after the finite check.

```js
const h=[1182720,619520,591360,571725,557568,532224,519750,506880,487872,485100,483840,465696,443520,441000,423360,406560,388080,369600,363825,352800,330750,304920,277200,266805,242550,207900,189000,121275,110250,101640,92400,81312,77616,73920,70560,69696,66528,63360,61952,60480,59136,56320].map(BigInt),D=2257920n;
const check=b=>{if(!b)throw Error("one-strip certificate");};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
check(h.length===42&&new Set(h.map(String)).size===42);
check(h.every(x=>42n*x>=D&&x<D));
let live=[];
for(let i=0;i<h.length;i++)for(let j=i+1;j<h.length;j++){
 const a=42n*h[i]*h[j],b=D*D;
 check(a!==b);
 if(a<=b&&43n*a>=42n*b)live.push([i+1,j+1,a,b]);
}
check(live.length===3);
const exits=[];
for(let m=42n;m<=229n;m++){
 live=live.flatMap(([i,j,a,b])=>{
   check(a!==b&&a*(m+1n)!==b*m);
   if(a>b||a*(m+1n)<b*m){exits.push([Number(m),i,j]);return [];}
   const n=m*b,d=(m+1n)*a,g=gcd(n,d);
   return [[i,j,n/g,d/g]];
 });
}
check(!live.length&&exits.map(z=>z.join()).join("|")==="54,4,26|155,19,21|229,1,30");
```

This is separate from the three-tile frame's marked arithmetic gate: the one-strip construction fills the entire count spectrum from 42 onward, while the marked exact-one star remains available along the three-step subladder.
