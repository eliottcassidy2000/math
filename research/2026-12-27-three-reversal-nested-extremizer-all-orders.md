# Exact all-order extremizer with three reversed arcs

Let T be obtained by reversing exactly three distinct arcs in a fixed
transitive order 0,1,...,n-1. For every n>=7 the unique maximizing
reversal triple in that named order is

    (0,n-1), (1,n-2), (2,n-3)

and the maximal directed Hamilton path count is

    H=6*4^(n-6)+28*3^(n-6)+13*2^(n-6)-11.

At n=6 there is a different unique maximum H=41, at
(0,4),(0,5),(1,5). At n=5 the maximum is 15 with four achievers,
and at n=4 the maximum is 5 with ten achievers. The result is
a restricted three-flip extremum, not unrestricted tournament
Hamilton maximization.

This extends the [two-flip nested theorem](https://github.com/eliottcassidy2000/each-problem/commit/80b294ac6e5af83ca24846aef56780bdd9306f8d).
The proof uses a small *all-order* integer certificate, not a large
finite-n census.

## 1. Relative-endpoint polynomials

Compress the endpoints of all three reversals to ordered labels
0,...,u-1 (3<=u<=6). Let g=(g_0,...,g_u) be the numbers of ordinary
vertices in the u+1 gaps. Each reversal triple is now one of
62 endpoint shapes: counts 1,16,30,15 for u=3,4,5,6.

Any Hamilton path uses an ordered subset of the three reversed
arcs as its descending steps. With s descents, express the path
as s+1 ascending runs. Every used reversed arc y->x fixes y as
the preceding run's maximum and x as the following run's minimum.
If a shared endpoint is assigned inconsistently or the required
minimum exceeds maximum, the descent order is impossible. Otherwise
assign each remaining marked vertex to a compatible run. All
ordinary vertices in a given gap then have the same set of compatible
runs, determined solely by those run bounds. Once assigned, the
ascending order within each run is unique.

Ignore initially the prohibition on traversing an *unused* reversed
arc in its old forward direction. The number of assignments for
this endpoint allocation is

    product_{j=0}^u r_j^g_j,

where r_j is the number of compatible runs, between 0 and4.
Summing over descent orders and marked endpoint allocations gives
an explicit finite positive polynomial U(g) upper-bounding H(g).

For the exact H(g), inclusion-exclusion handles unused reversals:
a forbidden forward contact (x,y) is possible only if both endpoints
are assigned to one run and no intermediate marked vertex is in
that run. Forcing that contact removes that run from every ordinary
gap between x and y. Inclusion-exclusion over these contacts gives
an exact signed sum H(g) of the same product monomials. All
subproblems are finite, and 0^0 is interpreted as 1.

## 2. Convexity reduction: concentrate ordinary sites

For any positive sum of such assignment terms with total ordinary
count k>0, weighted AM-GM gives

    product r_j^g_j <= sum_j (g_j/k) r_j^k,

including zero bases. Hence U(g) is at most the largest U obtained
by concentrating all k ordinary vertices in one gap. This is not
an assertion that the exact signed polynomial is convex.

The only shapes to separate are full matchings with all three
lower endpoints preceding all three higher endpoints. There are
six such shapes, with one common central gap between labels 2 and3.
When ordinary vertices are all in that central gap, their exact
polynomials in k=n-6 are as follows (coefficients ordered for
bases 0,1,2,3,4):

| reversed arcs in compressed labels | coefficients |
|---|---|
| 03,14,25 | 1,-3,5,20,6 |
| 03,15,24 | 1,-5,7,22,6 |
| 04,13,25 | 1,-5,7,22,6 |
| 04,15,23 | 1,-9,9,26,6 |
| 05,13,24 | 2,-9,12,26,6 |
| 05,14,23 | 1,-11,13,28,6 |

For k>=1 the last is strictly largest: subtract any other row
after multiplying each coefficient by its base (so exponent
becomes k-1), and check the suffix sums in bases 1..4 are
nonnegative with strict total. Summation by parts against the
increasing weights j^(k-1) proves the inequality at ALL k>=1.

For any of those six shapes with at least one ordinary vertex
outside the center gap, fix one such vertex in that outside gap a.
Apply AM-GM to the remaining k-1 vertices. Thus it suffices to
compare positive-polynomial upper bounds with one site in a
and all remaining sites in some gap b.

## 3. All-order certificate for everything else

Write k=n-6>=2. For the 56 other endpoint shapes compare each
single-gap concentration, using ordinary count k+6-u.
For the six separated matchings compare each one-outside-site
concentration as above. This gives exactly 579 polynomials in
k, with nonnegative coefficients and bases 0..4, with shifts
of the exponent by 6-u or -1 respectively.

Normalize all powers to t=k-2>=0. The desired nested answer has
coefficient vector (0,-11,52,252,96) for bases 0..4.
For each upper-bound polynomial subtract its normalized coefficient
vector from this target. Check the four suffix sums, starting at
bases 1,2,3,4. The minimum over the entire 579-bound bank is

    (12,24,54,24).

All are strictly positive! Since (1^t,2^t,3^t,4^t) is increasing
for t>=0, summation by parts proves strict domination uniformly
for EVERY integer k>=2. This proves uniqueness at n>=8 without
checking large n. At n=7, an exact finite census over just 1330
triples gives 123, uniquely the nested one. The n<=6 exceptions
come from the same census; independent subset-Hamilton DP agreed
through n=9. The all-order certificate uses only small integer
coefficients, so no large-n floating evaluation occurs.

## Complete replay

The code below constructs both polynomials from literal endpoints,
checks every integer suffix inequality, and verifies the finite
base orders. No arbitrary precision is needed for these small
coefficient certificates (all numbers here are exact JS integers).

```js
function comb3(E){let out=[];for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++)for(let c=b+1;c<E.length;c++)out.push([E[a],E[b],E[c]]);return out}
function orders(n){let out=[];function rec(a){out.push(a);for(let i=0;i<n;i++)if(!a.includes(i))rec(a.concat(i))}rec([]);return out}
function pol(u,E,exact){const G=new Map;function add(v,c){let k=v.join(",");G.set(k,(G.get(k)||0)+c)}
for(const O of orders(E.length)){let s=O.length,lo=Array(s+1).fill(-1),hi=Array(s+1).fill(u),a=Array(u).fill(-1),bad=false;for(let r=0;r<s;r++){const [x,y]=E[O[r]];hi[r]=y;lo[r+1]=x;for(const [v,i] of [[y,r],[x,r+1]])if(a[v]>=0&&a[v]!==i)bad=true;else a[v]=i}if(bad||lo.some((x,r)=>x>hi[r]))continue;for(let v=0;v<u;v++)if(a[v]>=0&&(v<lo[a[v]]||v>hi[a[v]]))bad=true;if(bad)continue;
const base=Array.from({length:u+1},(_,g)=>Array.from({length:s+1},(_,r)=>+(lo[r]<g&&hi[r]>=g)));
function rec(v){if(v===u){let forb=[];if(exact)for(let i=0;i<E.length;i++)if(!O.includes(i)){let [x,y]=E[i];if(a[x]===a[y]&&!a.slice(x+1,y).includes(a[x]))forb.push([x,y,a[x]])}
for(let mask=0;mask<(1<<forb.length);mask++){const B=base.map(x=>x.slice());let sign=1;for(let j=0;j<forb.length;j++)if(mask>>j&1){sign=-sign;let [x,y,r]=forb[j];for(let g=x+1;g<=y;g++)B[g][r]=0}add(B.map(x=>x.reduce((a,b)=>a+b,0)),sign)}return}
if(a[v]>=0){rec(v+1);return}for(let r=0;r<=s;r++)if(v>=lo[r]&&v<=hi[r]){a[v]=r;rec(v+1);a[v]=-1}}
rec(0)}
return [...G].filter(([k,c])=>c).map(([k,c])=>[k.split(",").map(Number),c])}
function core(){let all=[];for(let u=3;u<=6;u++){let E=[];for(let a=0;a<u;a++)for(let b=a+1;b<u;b++)E.push([a,b]);for(let arcs of comb3(E))if(new Set(arcs.flat()).size===u){let ex=pol(u,arcs,true),upper=pol(u,arcs,false);all.push({u,arcs,ex,upper})}}return all}
function evalp(p,gaps){let tot=0;for(let [v,c] of p){let w=c;for(let i=0;i<v.length;i++)w*=v[i]**gaps[i];tot+=w}return tot}
function concentrate(p,g){let C=Array(5).fill(0);for(let [v,c] of p)C[v[g]]+=c;return C}
function fixedone(p,g,h){let C=Array(5).fill(0);for(let [v,c] of p)C[v[h]]+=c*v[g];return C}
const C=core(), Min=Array(5).fill(Infinity);
let tests=0;
function certify(C,shift){
 const N=[0,-11,52,252,96],D=N.map((v,i)=>v-C[i]*i**(2+shift));
 let sum=0;for(let i=4;i>=1;i--){sum+=D[i];Min[i]=Math.min(Min[i],sum);if(sum<=0)throw Error("suffix")}
 tests++;
}
let table=[];
for(const g of C){
 const central=g.u===6&&g.arcs.every(([a,b])=>a<3&&b>=3);
 if(central){
   table.push([g.arcs,concentrate(g.ex,3)]);
   for(let a=0;a<=6;a++)if(a!==3)for(let b=0;b<=6;b++)
     certify(fixedone(g.upper,a,b),-1);
 }else for(let h=0;h<=g.u;h++)certify(concentrate(g.upper,h),6-g.u);
}
if(tests!==579||Min.slice(1).join(",")!=="12,24,54,24")throw Error("certificate");
const target=table.find(([arcs])=>JSON.stringify(arcs)===JSON.stringify([[0,5],[1,4],[2,3]]))[1];
if(target.join(",")!=="1,-11,13,28,6")throw Error("nested");
for(const [arcs,p] of table)if(p!==target){let sum=0;for(let i=4;i>=1;i--){sum+=(target[i]-p[i])*i;if(sum<0)throw Error("central suffix")}if(sum<=0)throw Error("uniqueness")}
function visit(n,u,f){let a=[];function rec(rem,g){if(g===u){a.push(rem);f(a);a.pop();return}for(let i=0;i<=rem;i++){a.push(i);rec(rem-i,g+1);a.pop()}}rec(n-u,0)}
for(let n=4;n<=9;n++){let best=0,when=[],count=0;for(const g of C){if(g.u>n)continue;visit(n,g.u,arr=>{count++;let v=evalp(g.ex,arr);if(v>best){best=v;when=[]}if(v===best){let labels=[],x=-1;for(let i=0;i<g.u;i++){x+=arr[i]+1;labels.push(x)}when.push(g.arcs.map(([a,b])=>[labels[a],labels[b]]))}})}console.log({n,count,best,ach:when.length,when})}
```

This method distinguishes positive cover assignments from the signed
correction for unused forward contacts. The key all-order simplification
is concentration by AM-GM only before inclusion-exclusion, followed
by a finite monotone-basis certificate comparing the positive bounds
to the exact signed target. It may extend to more reversals, but
the number of relative endpoint shapes and marked allocations grows.
