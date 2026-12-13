# Repeated hot amplitudes: exact chronology census and forest gluing

The [distinct-amplitude chronology census](https://github.com/eliottcassidy2000/abstract-structures/commit/3dbed66542bce240ed18f115a4244aa925852f35) counts all marked order classes. [Hardy's repeated-hot theorem](https://github.com/eliottcassidy2000/math/commit/247e9522a437b02b90fe89518c0f4094905b5fa3) instead counts ideals *inside* one class. Here is a census of the classes themselves with arbitrary multiplicities, after stable labeling. All amplitudes are ≥2.

For amplitude types i with multiplicities n_i, let two distinct types commute exactly if their amplitudes differ by one. A chronology class is a word modulo adjacent exchanges of commuting types. Its coordinates are its projections on pairs of **dependent** types, the pairs of distinct amplitudes at distance at least two. Stable labels preserve the order of copies of any one type. The class count is the coefficient of ∏ z_i^{n_i} in
```
1 / (1 − sum_i z_i + sum_{adjacent amplitudes i,j} z_i z_j).
```
In particular, if the dependency graph is a forest, that coefficient is
```
product_{dependency edges i,j} binom(n_i+n_j,n_i).
```
This is a count of distinct chronological records, not of end heights of a fold and not of changes permitted between actual primes.

## Why the two counts agree

Fixing all dependent pair projections fixes the order of each dependent pair of named occurrences and the order of same-type copies. The words with those fixed orders are the linear extensions of the resulting precedence poset. Adjacent exchanges of incomparable labels connect the extensions (sort toward a reference order), so no finer record is required.

For the generating function use the [Cartier–Foata inversion](https://irma.math.unistra.fr/~foata/paper/pub11.html), or its direct last-letter proof: for any nonempty class, the possible last labeled occurrences are the maximal elements of its poset, which commute pairwise and contain at most one copy of each type. Removing any subset of them gives a factorization as a shorter class followed by that commuting subset. The alternating sum over the subsets vanishes for nonempty classes and is one for the empty class. The commute graph is a subgraph of a path, so the only nonempty subsets used have size one or two, producing precisely the displayed denominator. Repeated multiplicities are encoded as exponents, not conflated with n distinct heights.

In a dependency forest, every assignment of the two-type projections is consistent. Remove a leaf i with sole neighbor j. Glue the remaining projection family by induction. In any representative of the resulting smaller class, insert the copies of i in their prescribed gaps among the j's, preserving their order. They have no other dependent neighbor, so no other read can be altered. Isolated types can go anywhere. Projections therefore vary independently, giving the product and an explicit construction, not just a count.

## Four to five

Four consecutive amplitudes a,b,c,d have exactly the dependency edges ac,ad,bd, a tree. If each occurs r times, the class count is binom(2r,r)^3. The mean number of different words per class (with classes weighted equally) is therefore binom(4r,2r)/binom(2r,r) ∼ 4^r/sqrt(2). In this family gluing pair projections is exact even when r is large.

For five consecutive amplitudes labeled 0,…,4, local pair reads are not freely assignable even if every dependency triangle is coherent: orient the dependency edges 0→3→1→4→0, and set 4→2→0. The unique triangle 0,2,4 is transitive, but the directed four-cycle obstructs any common order. The generating function still counts honest classes, whereas the edgewise binomial product overcounts. This is a concrete higher-overlap obstruction for relative-order data; it says nothing yet about primes supplying an optimal chronology.

## Exact replay (357 multiplicity profiles)

```js
function* words(c,p=[]){if(c.every(x=>!x)){yield p;return}for(let i=0;i<c.length;i++)if(c[i]){c[i]--;yield*words(c,[...p,i]);c[i]++}}
let memo=new Map;
function T(c){if(c.some(t=>t<0))return 0;let k=c.join(",");if(memo.has(k))return memo.get(k);if(!c.some(t=>t))return 1;
 let r=0;for(let i=0;i<c.length;i++){let v=c.slice();v[i]--;r+=T(v);if(i){v[i-1]--;r-=T(v);}}
 memo.set(k,r);return r;}
const F=x=>x<2?1:x*F(x-1);
const B=(m,n)=>F(m+n)/F(m)/F(n);
function key(w,k){let a=[];for(let i=0;i<k;i++)for(let j=i+2;j<k;j++)a.push(w.filter(x=>x===i||x===j).join(""));return a.join("/")}
let cases=0;
for(let m=1;m<=5;m++)for(let id=0;id<3**m;id++){
 let c=Array.from({length:m},(_,i)=>Math.floor(id/3**i)%3);if(c.reduce((u,v)=>u+v,0)>8)continue;
 let observed=new Set;for(const w of words(c))observed.add(key(w,m));
 if(T(c)!==observed.size)throw Error([c,T(c),observed.size]);
 if(m===4&&B(c[0],c[2])*B(c[0],c[3])*B(c[1],c[3])!==observed.size)throw Error(c);
 cases++;
}
console.log({cases});
```
