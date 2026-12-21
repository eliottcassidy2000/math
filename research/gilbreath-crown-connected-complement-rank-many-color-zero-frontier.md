# Connected complement read rank and the four-color zero frontier

Extends [Euler's many-color fixed-color bank](https://github.com/eliottcassidy2000/math/blob/5b37c55874ffeafab9bba5f46dd588dc46c0e294/research/euler-gilbreath-crown-many-color-zero-compression.md) with a general graph-rank formula that avoids large Vandermonde eliminations. The result resolves the four-color K=8 unrestricted question exactly: 480, not just a bound between 480 and 700.

## 1. Slope graph rank theorem for arbitrary connected complements

Write I for all width-K compositions into m≥3 colors, and M for the marginal map. Let A⊂I be the set of coordinate reads, and let U=I\A be nonempty and connected in unit-transfer adjacency. Create a graph on the mK named slopes (i,k), i=1..m, k=1..K. Every adjacent pair a,b∈U with b=a+e_i−e_j connects slope (i,a_i+1) to slope (j,a_j). Let g be the total number of graph components, including isolated vertices. Then
```
rank(reads_A | ker M) = |A|−g+1,
```
over every field, so the read map has all nonzero Smith factors units.

Proof: an additive marginal function C+Σ f_i(a_i) vanishes on U iff adjacent differences vanish and its value vanishes at one anchor. The differences are exactly the named slope equalities of the graph. There are g free common slopes, C is fixed by the anchor, and the one universal affine gauge removes one free dimension (the gauge vector is primitive over every field). Thus the dimension of additive functions supported on A is g−1. Subtract this from |A| using saturation of the marginal lattice. Because this dimension is field-independent, the claimed integral Smith conclusion follows.

Every common zero-neighborhood intersection A has connected complement as long as the opposite family is nonempty: its complement is the union of the complementary cap boxes of each opposing inventory. Each is unit-transfer connected; any two intersect because coordinatewise minimum caps have sum mK−Σ max(b_i,b'_i)≥(m−2)K≥K. This graph read-rank law is thus exact on *every* closed zero shore, not only one forbidden color. It replaces all rational/finite-field matrix rank calculations with a union-find on mK vertices. 

## 2. Exact unrestricted four-color frontier

For a common zero-neighborhood intersection c, take its full opposite d (all inventories zero to every c). The pair enlarges any original rectangle without decreasing read rank. Generate all distinct intersections by bitwise intersection of zero neighborhoods, then compute the rank on both shores by the theorem. The complete census:
```
K     closure intersections     maximum product     winning bank dimensions and count
3     70                        4                   2×2 (4)
4     208                       14                  7×2,2×7 (4 each)
5     568                       49                  7×7 (4)
6     1448                      112                 16×7,7×16 (4 each)
7     3480                      256                 16×16 (4)
8     7918                      480                 30×16,16×30 (4 each)
9     17326                     900                 30×30 (4)
10    36374                     1500                50×30,30×50 (4 each)
```
All counts include one empty and one full intersection. The maxima equal Euler's single-color bank, which is explicitly integral, so the upper bounds are attained. In contrast to three colors' 21 maximizing closures per orientation, here only the four choices of forbidden color remain at each orientation. There is no alternative max closure in these widths.

## 3. All-width upper bound when one rank-carrying shore component suffices

Let F(w)=binomial(w+m−1,m−1)−w−1 for m≥4,w≥0. Suppose A,B are closed zero shores, and one connected component of A already attains rank(A). Then the fixed-color product upper bound is valid at every width, even if B is a union of different corners.

By the unique forbidden-color/unit-transfer argument from the three-color theorem, each connected component is a translated simplex α+Comp(w), w=K−Σα_i. For any opposing b, forbidden color must remain the same on that component; hence b belongs to one of the high-color triangles b_i≥K−α_i+1. The rank of their union is at most Σ F(α_i−1), treating α_i=0 as contributing0, by Euler's high-color rank formula and subadditivity. If α has just one positive coordinate, the component itself has rank F(w), giving product at most F(w)F(K−w−1). If α has at least two positive coordinates, rank(A)≤binomial(w+m−1,m−1), while convexity and F(0)=0 give Σ F(α_i−1)≤F(K−w−2). (Discrete convexity follows from the binomial first difference minus one; repeatedly shift a positive residual to the largest one.) Furthermore F(w+1)≥binomial(w+m−1,m−1) because binomial(w+m−1,m−2)≥w+2. Thus the product is bounded by F(w+1)F(K−w−2), again within the single-color optimum by log-concavity of F. If α=0 the full simplex admits no nonempty opposing family.

Therefore any unrestricted counterexample at larger width must carry nontrivial independent hidden directions on **multiple disconnected components on both shores**. This sharply localizes the remaining many-color all-width problem.

## Replay
```js
function zeroMany(K,m){let A=[],E=[],idx=new Map();function rec(a,s){if(a.length===m-1){a=a.concat(s);idx.set(a.join(),A.length);A.push(a);return}for(let i=0;i<=s;i++)rec(a.concat(i),s-i)}rec([],K);let bits=A.map((_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(A.length))-1n,Z=A.map(a=>A.reduce((z,b,j)=>a.some((x,i)=>x+b[i]>K)?z|bits[j]:z,0n));for(let u=0;u<A.length;u++){let a=A[u];for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(i!==j&&a[j]){let b=a.slice();b[i]++;b[j]--;let v=idx.get(b.join());if(v>u)E.push([bits[u]|bits[v],i*K+a[i],j*K+a[j]-1]);}}
let C=new Set([full]);for(let z of Z){let B=[];for(let c of C)B.push(z&c);for(let b of B)C.add(b);if(C.size>3000000)return {K,m,censored:true,n:C.size}}
let R=new Map(),pc=x=>{let s=0;while(x){x&=x-1n;s++}return s};function rank(c){if(c===full)return A.length-m*K;if(R.has(c))return R.get(c);let par=Array.from({length:m*K},(_,i)=>i),f=x=>par[x]===x?x:par[x]=f(par[x]),g=m*K;for(let [mask,i,j] of E)if(!(mask&c)){let x=f(i),y=f(j);if(x!==y){par[x]=y;g--;}}let r=pc(c)-g+1;R.set(c,r);return r}
let best=0,opts=[],shape=new Map();for(let c of C){if(!c)continue;let d=Z.reduce((mask,z,i)=>(z&c)===c?mask|bits[i]:mask,0n);if(!d)continue;let a=rank(c),b=rank(d),v=a*b;if(v>best){best=v;opts=[];shape.clear()}if(v===best){let key=a+","+b;shape.set(key,(shape.get(key)||0)+1);opts.push([c.toString(),d.toString()])}}
return {K,m,n:C.size,best,shape:[...shape],opts}}
const results=[4,14,49,112,256,480,900,1500];
for(let K=3;K<=10;K++){let x=zeroMany(K,4);if(x.best!==results[K-3])throw Error("width "+K);console.log(K,x.n,x.best,x.shape)}
```

The slope graph is a direct K4 named-relation dictionary: adjoining a variable becomes a new vertex, but an adjacent transfer identifies exactly two slope marks. The rank loss counts connected components rather than total scalar data, directly joining the Ferrers seam/Young boundary and cumulant-style missing mixed direction. These are finite support-table results, not claims about consecutive primes.
