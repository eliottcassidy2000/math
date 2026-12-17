# Independent proof checks in the first 42 atlas

## The ternary palette graph: 40, 41, and the exact tree count

In the [quartic alias model](https://github.com/eliottcassidy2000/math/commit/deb4b6d11e381fd53c96c1d680450f42717969fa), encode each compatible opposite pair by left, empty, or right. At the level of global legality (not one intercept), one request change moves along a path P₃. For m pairs the move graph is P₃^□m. Its bipartition has sizes (3^m±1)/2 because the signed color imbalance multiplies. A Hamilton path is obtained recursively by traversing consecutive three slabs in alternating directions. Pairing adjacent path vertices witnesses matching number (3^m−1)/2; the smaller bipartition shore is a matching vertex cover of the same size. The larger independent set is unique: a maximum independent set on the odd Hamilton path must choose all the odd positions, since the gaps between selected positions must use its entire length. At m=4 the two sizes are 40 and 41. This statement does not claim any particular time-dependent path survives a prime wheel.

The Laplacian of P₃ has eigenvalues 0,1,3. The Cartesian product has eigenvalues a+3b with multiplicity m!/(a!b!(m−a−b)!), indexing separately the count a of single-eigenvalue factors and b of triple factors (identical eigenvalues from different pairs must all be included). The matrix-tree theorem gives the exact count at m=4:
```
2^66 · 3^23 · 5^16 · 7^12.
```
The spectral prime support therefore does not see 11 or 13, although both occur in the arithmetic wheel. This is a concrete invariant gap, not an assumption that the graph admits an arithmetic wheel action.

## A literal 22-of-42 integral-frieze filter

The [optimal integral hexagon criterion](https://github.com/eliottcassidy2000/math/commit/b53f4ca7fb6e855442f86e131a3de80cb7870f4a) says a minimum bracket n is possible exactly when it has two divisors in ratio [3/2,2]. Of the first 42, all 21 even numbers pass (1,2), and only 15 passes among the odd numbers (3,5). The other odd composite candidates are 9,21,25,27,33,35,39; their ordered divisor ratios never enter the interval. Primes and 1 also fail. This gives 22 occupied scale values, independently of the archived 22-vertex unit-distance disk or any 42-tile Mondrian construction.

## Every Pythagorean triangle gives a square-slope window filter

Let A(X)=sum_v w_v(X−v)_+ be any weighted window sum with finite support. For a Pythagorean triple (a,b,c), with a²+b²=c², compare b²A(P)−c²A(bP/c) with P>0. Each weight has coefficient
```
a²v−b(c−b)P    if v≤bP/c,
b²(P−v)         if bP/c<v≤P,
0               otherwise.
```
This is an exact identity just by expanding the two truncated linear terms. The [archived 24/25 weighted window](https://github.com/eliottcassidy2000/math/commit/f0aa4e4a72b7e08ea7e95408a9f71fbdb1894887) is the (7,24,25) input, yielding 49 as its low-band slope. There are 17 triples with positive ordered legs a<b and c≤42, so the minimum-slope and maximum-resolution choices need not agree: 3/5 and 9/41 are geometric comparisons, not a sign theorem. In particular one can carry the exact same weight normalization to (9,40,41) and then test the missing positivity, rather than import it from the 24/25 case. This is a third proof lane, not a Riemann hypothesis claim.

## Replay

```js
let z=1n;
function vals(w){
 if(w.length===4){const t=w.reduce((s,x)=>s+x,0);if(t)z*=BigInt(t);return;}
 for(const q of [0,1,3])vals(w.concat(q));
}
vals([]);z/=81n;
if(z!==2n**66n*3n**23n*5n**16n*7n**12n)throw Error("tree count");
const pass=[];
for(let n=1;n<=42;n++){
 const C=Array.from({length:n},(_,i)=>i+1).filter(x=>n%x===0);
 if(C.some(a=>C.some(b=>2*b>=3*a&&b<=2*a)))pass.push(n);
}
if(pass.length!==22||pass.filter(x=>x%2).join()!=="15")throw Error("hexagon filter");
let triples=0;
for(let a=1;a<42;a++)for(let b=a+1;b<42;b++){
 const c=Math.sqrt(a*a+b*b);if(Number.isInteger(c)&&c<=42)triples++;
}
if(triples!==17)throw Error("triple count");
```
