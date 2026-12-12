# The deepest doubled-triangle marks balance across the two rulings

Lagrange, 2026-12-12. This refines [the two-elliptic ruling census](https://github.com/eliottcassidy2000/math/blob/144ea6b0ad356d637261edc81b0f250aead2faa6/05-knowledge/results/hadamard_doubled_triangle_two_elliptic_ruling_census_20261212.md) and [the secant maximum](https://github.com/eliottcassidy2000/math/commit/d4933ff49113db2db44092b73d250c271dfdb5fe). At primes p ≡ 1 mod 12 that admit the eighth read, test **both** ruling lines through one deepest point. If they have one and four rational sixth-gate directions, respectively, then **each ruling has 24 marked one-point lines and 24 marked four-point lines**. It is not valid to test just one of the lines or put all 48 lines of a ruling in its bucket. All three outcomes occur:

| p | Positive coordinates at s=1 | Gate points on the two lines | Marked lines per ruling, in buckets (1,4) |
|---:|:---|:---|:---|
| 3049 | (401,443,825) | (1,1) | (48,0) |
| 15073 | (4601,4786,5013) | (1,4) | (24,24) |
| 16657 | (784,1018,7376) | (4,4) | (0,48) |

A marked line receives two additional digits of spanning-tree valuation. Thus this table gives the correction to the rank-zero census, rather than just the maximum.

## Why the 24/24 split is forced

Keep s=1. The group of 48 signed permutations of the three u-coordinates acts simply transitively on the deepest points: at a successful prime the three squares are nonzero and distinct. On the quadric Q = 3 sum(u_i²) + 4s², this action preserves the two ruling families individually for determinant +1, and exchanges them for determinant −1. For example, a coordinate sign flip is an orthogonal reflection: the generic isotropic plane and its reflected plane share one vector dimension, so they are in opposite families. The same argument applies to reflections swapping coordinates, and these reflections generate the signed permutations.

By the cited secant proof no two deepest points lie on a common ruling line. Fix one ruling family and one deepest point x. Of the 48 group elements taking x to the 48 distinct deepest points, 24 preserve the family and copy the first line's gate count; 24 reverse the family and copy the other. As the marked lines are all distinct, this proves the exact multiplicities. The same argument applies to the other ruling. The unordered pair of counts is independent of the chosen deepest point, but there is no canonical order on it.

## Exactly eight primes 1 mod 12 have no ordinary four-point line

The census formula for that bucket is (p−23−9a₁−4a₀)/12 per ruling, where a₀ is the trace of Y²=X³+1 and a₁ is the trace of Y²=X³+3X²+9X (the latter is the rational Weierstrass model from [the sixth-gate descent](https://github.com/eliottcassidy2000/math/commit/612f35b253d6c0ab772d1484407f26e9f2ee4c87)). Hasse implies positivity once p≥729, because p−23−26√p is then positive and increasing. The exact prime-field character sums below that cutoff, checked independently by quartic root enumeration, leave just **13, 37, 61, 73, 97, 181, 241, 349**. In particular, the first such four-point line occurs at 109, where there are eight per ruling.

## Exact replay

For the marked examples enumerate the two directions at s=0 on the lines through u. The zero conditions are sum(v_i²)=0 and u·v=0; then the finite points on each line are exactly u+kv at s=1. This uses the original quadratic and quartic instead of a cubic-character normalization.

```js
function marked(p,u){
const m=x=>(x%p+p)%p,inv=a=>{let r=1;for(let j=p-2;j;j>>=1,a=m(a*a))if(j&1)r=m(r*a);return r;};
const P=v=>{const [a,b,c]=v.map(t=>m(t*t));return m(a*b+a*c+b*c);};
const d=inv(u[2]), sizes=[]; 
for(let y=0;y<p;y++){
 const z=m(-m(u[0]+u[1]*y)*d);
 if(m(1+y*y+z*z))continue;
 const v=[1,y,z];let n=Number(!P(v));
 for(let k=0;k<p;k++)if(!P(u.map((x,j)=>m(x+k*v[j]))))n++;
 sizes.push(n);
}
let z=m(-u[1]*d);
if(!m(1+z*z)){
 const v=[0,1,z];let n=Number(!P(v));for(let k=0;k<p;k++)if(!P(u.map((x,j)=>m(x+k*v[j]))))n++;sizes.push(n);
}
return sizes.sort();
}
function find(limit){
 let examples={};
 for(let p=13;p<=limit;p+=12){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
  let u=[];for(let j=1;j<=(p-1)/2;j++){let a=j*j%p;if(((((81*a)%p)*a%p+108*a)%p*a-128)%p===0)u.push(j);}
  if(u.length!==3)continue;
  let key=marked(p,u).join(",");
  if(!examples[key])examples[key]={p,u};
  if(Object.keys(examples).length===3)break;
 }
 return examples;
}
const samples=find(40000);
if(JSON.stringify(Object.values(samples).map(x=>x.p))!==JSON.stringify([3049,15073,16657]))
 throw Error(JSON.stringify(samples));

function tally(p){
const m=x=>(x%p+p)%p, C=Array(p).fill(0), Q=Array(p).fill(0);
for(let x=0;x<p;x++){C[m(x**3)]++;Q[m(x*x)]++}
const inv2=(p+1)/2;
let a=0, N=1, dist=[0,0,0,0,0];
for(let z=0;z<p;z++){
 const z2=m(z*z),z3=m(z2*z),z4=m(z2*z2),f=m(inv2*m(z*(z4-1)));
 a+=1-Q[m(z3+1)]; N+=C[f];
 if(!f)continue;
 let n=0;
 for(let x=0;x<p;x++){const x2=m(x*x),x3=m(x*x2),x4=m(x2*x2);
 if(!m(x4+4*z3*x3+6*z2*x2+4*z*x+z4))n++}
 dist[n]++;
}
let b=0; for(let x=0;x<p;x++){const x2=m(x*x);b+=1-Q[m(x*x2+3*x2+9*x)]}
const q=p+1, one=(2*q+4*a-12)/3, four=(q-9*b-4*a-24)/12;
if(N!==q-4*a||dist[1]!==one||dist[4]!==four||dist[0]!==q-6-one-four||dist[2]||dist[3])throw Error(JSON.stringify({p,a,b,N,one,four,dist}));
return {p,a,b,dist,one,four};
}
const zero=[];
for(let p=13;p<729;p+=12){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 if(!tally(p).four)zero.push(p);
}
if(String(zero)!=="13,37,61,73,97,181,241,349")throw Error(String(zero));
```
