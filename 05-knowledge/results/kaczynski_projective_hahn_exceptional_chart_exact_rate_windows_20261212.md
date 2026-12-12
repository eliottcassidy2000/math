# Exact rate windows of the three exceptional Hahn-equality tournament charts

**Finite-exact theorem for real gap mixtures.** The exceptional gap counts from [the Hahn equality calculation](https://github.com/eliottcassidy2000/math/commit/9e2e3d43663e420ed92766718d181209e24d8df9) have these full positive-rate windows:
```
depth N   gaps h   all feasible positive k
2         3        (0,1] ∪ {2}
4         7        (0,3] ∪ {4,5,6}
6         13       (0,7] ∪ {8,9,10,11,12}.
```
This extends [Euler's local positive-k perturbation](https://app.slack.com/archives/C0CR5PHT4LR/p1797047146353799) to an exact rate diagram for each fixed chart. It does not claim that these gap counts are minimal throughout the feasible intervals. Rational rates in the table can use the named selector compiler, whose cost is separate.

## Integer-only interval proof

In the allowed gap-count grid A=0,...,h, a facet of the degree-N moment hull has N simple roots at distinct grid points, and its sign is constant on the remaining grid. Conversely every such polynomial determines a facet because those N moment-curve vertices are affinely independent. This is [Euler's finite compiler criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797046816305499), using a direct root-subset enumeration here.

Expand a nonnegative facet in the rising basis, F(A)=∑_j c_j(A)_j. Its target expectation has positive denominator ∏_(j=1)^N(k+j); the integer numerator is
```
p(k)=c_0 ∏_(i=1)^N(k+i) + ∑_(j=1)^N c_j (h)_j k ∏_(i≠j)(k+i).
```
For the open unit interval (b,b+1), put k=(b+(b+1)z)/(1+z), z>0. Thus (1+z)^N p(k) is an integer polynomial in z; nonnegative coefficients certify the entire closed interval, and nonpositive coefficients with at least one negative certify strict negativity throughout its interior.

For each chart, on all unit intervals through h−N, **all** facet transforms have nonnegative coefficients (1,534 coefficient-vector checks, replay below). In every open unit interval above h−N and below h−1 the following one facet has nonpositive coefficients with a strict negative:
```
h=3:   [1,2]
h=7:   [3,4,5,6]; [4,5,6,7]; [0,1,5,6]
h=13:  [7,8,9,10,11,12]; [8,9,10,11,12,13]; [0,1,9,10,11,12];
       [0,1,10,11,12,13]; [0,1,2,3,11,12]
```
Here each list is its set of roots, ordered by rate interval. Every integer 1≤k≤h−1 is feasible by keeping below the maximum of k distinguished sentinel priorities. For k>h−1 the required variance of A, [from the two-site moments](https://github.com/eliottcassidy2000/math/commit/aea10991d80e47ab42bb17175d04403edb16b831), is negative. These checks exhaust the positive rate line.

## Exact replay

```javascript
function mul(p,b){let q=Array(p.length+1).fill(0n);
 p.forEach((x,i)=>{q[i]+=b*x;q[i+1]+=x});return q}
function bin(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
function transform(p,a,b){a=BigInt(a);b=BigInt(b);
 let N=p.length-1,q=Array(N+1).fill(0n);
 for(let i=0;i<=N;i++)for(let j=0;j<=i;j++)for(let l=0;l<=N-i;l++)
  q[j+l]+=p[i]*bin(i,j)*a**BigInt(i-j)*b**BigInt(j)*bin(N-i,l);
 return q}
function facets(h,N){const out=[];
 function visit(a,start){
  if(a.length<N){for(let i=start;i<=h-(N-a.length)+1;i++)visit([...a,i],i+1);return}
  let sign=0;
  for(let i=0;i<=h;i++){if(a.includes(i))continue;
   const q=a.reduce((v,r)=>v*Math.sign(i-r),1);if(sign&&sign!==q)return;sign=q;}
  let p=[BigInt(sign)];
  for(const r of a){const q=Array(p.length+1).fill(0n);
   p.forEach((x,j)=>{q[j]-=BigInt(r+j)*x;q[j+1]+=x});p=q}
  let num=Array(N+1).fill(0n);
  for(let j=0;j<=N;j++){
   let q=[1n];for(let l=1;l<=N;l++)if(l!==j)q=mul(q,BigInt(l));
   if(j>0)q.unshift(0n);
   let prod=1n;for(let l=0;l<j;l++)prod*=BigInt(h+l);
   for(let l=0;l<q.length;l++)num[l]+=q[l]*p[j]*prod;
  }
  out.push({a,num});
 }
 visit([],0);return out;
}
const check=(a,b)=>{if(!a)throw Error(b)};
for(const [h,N,count,witnesses] of [
 [3,2,4,[[1,2]]],
 [7,4,20,[[3,4,5,6],[4,5,6,7],[0,1,5,6]]],
 [13,6,210,[[7,8,9,10,11,12],[8,9,10,11,12,13],[0,1,9,10,11,12],
          [0,1,10,11,12,13],[0,1,2,3,11,12]]]
]){
 const F=facets(h,N);
 check(F.length===count,"facet count");
 for(let j=0;j<h-N;j++)for(const f of F)
  check(transform(f.num,j,j+1).every(c=>c>=0n),"good interval");
 for(let i=0;i<witnesses.length;i++){
  const j=h-N+i,f=F.find(f=>f.a.join()===witnesses[i].join());
  check(f,"witness is a facet");
  const q=transform(f.num,j,j+1);
  check(q.every(c=>c<=0n)&&q.some(c=>c<0n),"bad interval");
 }
}
```

## Archive draws

- [Marked jump-zonotope facets](https://github.com/eliottcassidy2000/math/commit/f942f58f76c79f80c4cf31f600407d16030efb87): use exact facet certificates to separate a true feasible set from a visual crossing.
- [AMM binomial-ratio interval certificate](https://github.com/eliottcassidy2000/math/commit/38dcf161de15a32bc8a204d3e1075b1e771187b2): keep a rational inequality on a whole interval, not a collection of sampled signs.
- [Paley facet deficits](https://github.com/eliottcassidy2000/math/commit/8de217e9f2ea2cfcd90881389a5c9b3c9a17214b): individual faces carry distinct arithmetic data. Here the obstruction switches to another facet at each integer rate.
