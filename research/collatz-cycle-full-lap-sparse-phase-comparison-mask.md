# A sparse mask for full-lap Collatz phase comparisons

Extends the [full-return Farey-window certificate](https://github.com/eliottcassidy2000/math/blob/ca4df65de3f38e327f97f394d91e24aab7346312/research/collatz-full-return-charge-farey-window.md). On the stated inputs of [the 447-row period list](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), 15 rows have fully determined mantissa order, including the first four; the maximum number of vulnerable positive time lags on any row is 782.

Take the cycle minimum as site zero. At site i the fractional log height is the fractional part of i log₂3+C_i/ln2, where C_i is the cumulative sum of log(1+1/(3x_j)) through j<i. Interpolate the correction from zero to its actual value. Over each proper forward segment, the difference between the two corrections is positive and less than Δ=h ln2−k ln3, the full-lap increment. Therefore two sites can cross on the circle only at a lag q in the set B defined by 1≤q<k and 0<ceil(q log₂3) ln2−q ln3<Δ. The only sites that can cross the marked cut at zero also have indices in B. Delete these at most 782 labels. On the remaining board orient each edge by the order from the cut; every vertex has at most 2|B| potentially changed incident comparisons. If B is empty the ideal order determines the whole board. The actual normalized mantissas of distinct odd sites cannot tie, because a tie makes their ratio a power of two. No existence inference follows from this mask.

Use the Farey parents a/b above and c/d below from the previous certificate. Write their defects as U>Δ and −L<0. A candidate integer pair (p,q) is uniquely u(a,b)+v(c,d). The coefficient u=d(p−q log₂3)+q(d log₂3−c)>0. If v≤0, its defect is ≥U. Hence u,v≥1; just enumerate ub+vd<k and 0<uU−vL<Δ in a narrow interval of v. Since Δ<ln2 the eligible p is unique for each q.

Exact replay, with csv set to the source list:
```js
const S=10n**75n;
function ln(q){let t=0n;for(let i=0n;i<160n;i++)t+=2n*S/((2n*i+1n)*q**(2n*i+1n));return [t,t+161n+4n*S/q**321n]}
const [l2,u2]=ln(3n),[l3,u3]=ln(2n);
const a=101470897268921n,b=64021008208555n,c=83130157078217n,d=52449289519716n;
const U0=a*l2-b*u3,U1=a*u2-b*l3,L0=d*l3-c*u2,L1=d*u3-c*l2;
if(a*d-b*c!==1n||L0<=0n)throw Error('basis');
let rows=0,free=0,max=0;
for(const line of csv.trim().split(/\r?\n/).slice(1)){
 const [n,k,h]=line.split(',').map(BigInt), D0=h*l2-k*u3,D1=h*u2-k*l3;
 if(D0<=0n||U0<=D1||D1>=l2)throw Error('charge');
 let count=0;
 for(let u=1n;u*b<k;u++){
  const cap=(k-1n-u*b)/d;
  for(let v=(u*U0-D1)/L1+1n;v<=cap&&v*L0<u*U1;v++){
   const lo=u*U0-v*L1,hi=u*U1-v*L0;
   if(hi<=0n||lo>=D1)continue;
   if(lo<=0n||hi>=D0)throw Error('undecided');
   count++;
  }
 }
 if(rows<4&&count!==0)throw Error('first four');
 if(!count) free++;
 max=Math.max(max,count);rows++;
}
if(rows!==447||free!==15||max!==782) throw Error('replay');
```
