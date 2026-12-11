# Balanced antipodal digit forests: the exact carry breakpoint

For erased multinomials, fix a prime p, spacing d≥2 dividing p+1 (not necessarily equal to p+1), and a positive row N. Suppose its canonical base-p digit tokens have equally many at even and odd exponents, x of each. In particular d divides N. Write h=(p+1)/d. Expand the digit forest all the way to unit tokens, and let E be the number of split nodes at positive even exponent in this full forest. From digits c_j,
```
E = Σ_j c_j Σ_{2≤i≤j, i even} p^(j-i).
```

Let M(t) be the maximum number of nonempty zero-sum packets modulo d obtainable after exactly t splits, for 0≤t≤(N−2x)/(p−1). Then
```
t ≤ 2E:  M(t) = x + (p−1) floor(t/2) + (h−1)(t mod 2).
t ≥ 2E:  M(t) = x + (p−1) E + (h−1)(t−2E).
```
The erased r-part multinomial gcd has valuation given by the first t with M(t)≥r, by [Fermat's split-distance theorem](https://github.com/eliottcassidy2000/math/commit/9af8486a845d0ee1b1ade150d82f869461bb3f18). The first regime has alternating packet gains h−1 and p−h. Once the even nodes are used up, every gain is h−1. The plateau in the [full antipodal spacing result](https://github.com/eliottcassidy2000/math/commit/bdb5ef44fa86115c66cd2216b66eb35146be0fa6) is the special case h=1.

## Proof

Every token is +1 or −1 modulo d. For color counts X,Y, every minimal packet is either a mixed pair or d identical colors. The maximum is min(X,Y)+|X−Y|/d (maximize the mixed pairs; for d=2 their number makes no difference). After t splits, a of which were even, X+Y=2x+(p−1)t and (X−Y)/d=h(t−2a). Thus the maximum for that state is
```
x + ((p−1)t − (d−2)h |t−2a|)/2 .
```
It is at most the value obtained at imbalance 0 or 1 according to parity when t≤2E, and at imbalance t−2E once t≥2E, since a≤E.

A legal word attaining these bounds *at every prefix* is obtained by pairing opposite parities. If an even nonunit token is available, split it then one of the resulting odd children. Otherwise, if an odd token of exponent at least 3 is available, split it then one of the resulting even children. These are always legal pairs. If neither applies, the only unsplit nonunits have exponent 1, so there are no unused even split nodes anywhere in the remaining forest. Exactly E pairs have therefore been executed. Remaining moves are all odd, attaining the second bound. This gives the formula by (d−2)h=p+1−2h. As usual a partition into M(t) packets can be coarsened to any strictly positive smaller arity.

## Example and boundary

At N=126=5³+1, p=5, d=3, E=5. The packet maximum starts 1,2,5,6,9,…,21 at t=10, then rises by one per split through 42 at t=31. In particular 21, 22 and 42 parts have valuations 10, 11 and 31.

Balance is not cosmetic: for N=20=2·7+6, p=7, d=4, at t=1 the arithmetic nearest-balance choice would split an even token and allow six packets. All initial even tokens are units, so that split is impossible. The only available parity leaves four packets, and the exact valuation for five parts is two. To treat unbalanced rows, one must account for which parities are available, not just the global quotas. This is a finite digit-forest statement, separate from Gaussian interpolation or an absolute shtuka.

## Archive draws

* [Marked piecewise-affine parity map](https://github.com/eliottcassidy2000/math/commit/ce3cb8ef59b5c7dbddf2d0aafac3e44568954319): retain parity as a mark before simplifying the envelope.
* [Composition exhaustion](https://github.com/eliottcassidy2000/math/commit/56b6416b2da1507f237ccc967597e4368baccf3c): certify exhaustion from unavailable moves, not a numerical plateau.
* [Adaptive tree read budgets](https://github.com/eliottcassidy2000/math/commit/ed20b376ea1b69554b830426c10f2f867e505507): test whether one adaptive path is optimal for every prefix; here it is, via a self-providing opposite child. Euler's radius-adaptive prime selection suggested the same scheduling question, not a mathematical implication between the two models.

## Exact replay

Independent factorial-valuation optimization: 150,916 balanced cases, including 85,727 after the breakpoint, plus the unbalanced counterexample.

```js
function digits(n,p){const a=[];while(n){a.push(n%p);n=Math.floor(n/p);}return a;}
function Emax(a,p){let E=0;for(let j=2;j<a.length;j++)for(let i=2;i<=j;i+=2)E+=a[j]*p**(j-i);return E;}
function packet(a,p,d,t){
 const x=a.filter((_,i)=>i%2===0).reduce((s,b)=>s+b,0),y=a.reduce((s,b)=>s+b,0)-x;
 if(x!==y)throw Error("requires balance");
 const E=Emax(a,p),h=(p+1)/d, u=Math.min(t,2*E);
 return x+(p-1)*Math.floor(u/2)+(h-1)*(u%2+Math.max(0,t-2*E));
}
function directDP(p,d,cap,check){
 const F=Array(cap+1).fill(0);
 for(let i=1;i<=cap;i++){let v=0;for(let t=i;t%p===0;t/=p)v++;F[i]=F[i-1]+v;}
 const m=Math.floor(cap/d);let s=Array.from({length:m+1},(_,n)=>n?F[n*d]:-Infinity);
 for(let r=2;r<=m;r++){
  const q=Array(m+1).fill(-Infinity);
  for(let n=r;n<=m;n++)for(let j=1;j<=n-r+1;j++)q[n]=Math.max(q[n],F[j*d]+s[n-j]);
  s=q;for(let n=r;n<=m;n++)check(n*d,r,F[n*d]-s[n]);
 }
}
let checks=0, post=0;
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37])for(let d=2;d<=p+1;d++)if((p+1)%d===0){
 const table=new Map();
 for(let n=d;n<=600;n+=d){const a=digits(n,p),sgn=a.reduce((s,c,j)=>s+(j%2?-c:c),0);if(sgn)continue;
  const E=Emax(a,p),S=a.reduce((s,b)=>s+b,0),z=(n-S)/(p-1),v=Array(n/d+1).fill(-1);
  for(let t=0,r=1;t<=z;t++)while(r<=packet(a,p,d,t))v[r++]=t;
  if(v.at(-1)<0)throw Error("terminal");
  table.set(n,[v,2*E]);
 }
 directDP(p,d,600,(n,r,v)=>{const a=table.get(n);if(!a)return;if(a[0][r]!==v)throw Error([p,d,n,r,v]);checks++;if(v>a[1])post++;});
}
const example=[...Array(32)].map((_,t)=>packet(digits(126,5),5,3,t));
if(example[10]!==21||example[11]!==22||example[31]!==42)throw Error(example);
let edge;directDP(7,4,20,(n,r,v)=>{if(n===20&&r===5)edge=v});if(edge!==2)throw Error(edge);({checks,post,example,edge});
```
