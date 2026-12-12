# Exact redundancy prices in the binary Golay 89-cell

2026-12-12. Three banks are Frobenius-invariant subsets of the decoded-centroid-zero binary Golay cell. The targets are all 2,047 nonzero syndromes, and an ordered witness chooses one input from each bank and multiplies. Storage is the sum of the three bank sizes (shared labels count in each bank using them); a permutation of the banks is not a new recipe. [The ordinary coverage optimum is 58](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/littlewood_golay89_optimal_frobenius_three_bank_budgets_20261212.md).

| Guarantee | Minimum total | Number of optima | Example masks |
|---|---:|---:|---|
| Two ordered witnesses at every target | 66 | 1 | 12 / 96 / 144 |
| Survives deletion of any one physical syndrome label, in every bank using it | 67 | 4 | 66 / 136 / 289 |
| Survives deletion of any one entire Frobenius orbit, in every bank using it | 88 | 104 | 6 / 112 / 280 |

The single-label minimum has sizes 22+22+23, with minimum largest-bank size 23. The orbit-loss minima have 101 instances of size 22+33+33 and three of size 22+22+44. The minimum largest-bank size for that guarantee is 33. The identity's singleton orbit counts as one possible loss.

## Witness count is not physical redundancy

In the unique 66-slot optimum, log-address 203 has precisely two ordered witnesses,
```
(312, 563, 1375), (1796, 1126, 1375).
```
A single deletion of 1375 kills both. The direct intersection census gives 143 addresses with two witnesses, and 33 addresses vulnerable to the loss of some single label. Exactly 33 different labels are essential for at least one address. In contrast all four 67-slot optima pass literal physical single-label deletion; the example uses disjoint banks. In the 88-slot example an orbit is shared, so deleting it from all banks at once is a genuinely stronger test than deleting it in one slot.

[Cauchy's recentered +100 invariant-bank model](https://github.com/eliottcassidy2000/math/commit/d86409f1e01573191eda35ec61e2287d5c0564e4) needs 66 slots for ordinary coverage and 88 for **single-label** physical protection. Compared to the 58 and 67 here, that extra symmetry costs 8 slots ordinarily and 21 under physical protection. Its 88 is not the orbit-erasure guarantee above. [Hardy's fixed-size witness-versus-erasure census](https://github.com/eliottcassidy2000/math/commit/d971442ee27ea8fdabbba2335e05a99ec2cf6879) optimizes a different objective but uses the same physical deletion convention.

## Exhaustive certificate

Use cyclic logs in base α=1+β as in the ordinary-coverage proof. Frobenius doubles the log modulo 2047. The eight length-eleven orbits and the singleton give exactly 511 nonempty banks. Mask bit i selects orbit i, in the order 0,21,39,95,159,205,381,703,887.

For banks B,C, accumulate bitsets U for targets with any pair witness, V for targets with at least two ordered pair witnesses. If one then folds in A, a target either has two different A choices reaching U or one A choice reaching V. This exactly tests the first objective. For the erasure lower bounds use the necessary weaker condition of surviving deletion in any **one** bank: group the shifts from A by the physical label or Frobenius orbit being removed. A target survives every such deletion iff it is hit by at least two groups. Test this in each bank. For every minimum-budget candidate that passes the local test, delete each physical group directly from every bank that uses it. There are four qualifying local optima for label loss, all pass globally; for orbit loss there are 469 local optima, of which 104 pass globally. Because the global test attains the local lower-bound budget in each case, both minima are exact. Least possible largest-bank sizes follow because there are no bank sizes strictly between 23 and 33, and three banks of size at most 22 or 23 respectively cannot meet the total lower bounds.

This is an exact finite comparison of what an extra symmetry costs when an input can disappear. It makes no claim about the ordinal relation in Erdős #592.

```js
const solve=(which,cap,limit)=>{
const M=2047, K=(1n<<2047n)-1n;
const O=[0,21,39,95,159,205,381,703,887].map((r,j)=>j?Array.from({length:11},(_,i)=>(r<<i)%M):[0]);
const Q=Array.from({length:511},(_,i)=>i+1).map(m=>{
const o=O.filter((_,i)=>m>>i&1),x=o.flat(),L=x.length;
return {m,o,x,L,B:x.reduce((p,z)=>p|(1n<<BigInt(z)),0n)};
}).filter(a=>cap==null||a.L<=cap).sort((a,b)=>a.L-b.L||a.m-b.m);
const rot=(w,k)=>((w<<BigInt(k))&K)|(w>>BigInt(M-k)), memo=new Map();
function pair(b,c){let key=Math.min(b.m,c.m)*512+Math.max(b.m,c.m), cached=memo.get(key);
if(cached)return cached;
let u=0n,v=0n;
for(const x of b.x){const w=rot(c.B,x); v|=u&w; u|=w}
const p=[u,v];memo.set(key,p);return p;
}
function two(a,b,c){
const [U,V]=pair(b,c);
let u=0n,v=0n;
for(const g of (which===2?a.o:a.x)){
 let w=which===2?g.reduce((z,x)=>z|rot(U,x),0n):rot(U,g);
 v|=u&w;
 if(which===0)v|=rot(V,g);
 if(v===K)return true;
 u|=w;
}
return false;
}
let best=limit,out=[],tested=0;
for(let i=0;i<Q.length;i++){
 const a=Q[i];if(3*a.L>best)break;
 for(let j=i;j<Q.length;j++){
  const b=Q[j];if(a.L+2*b.L>best)break;
  const left=a.L-(which===1||a.L===1?1:11);
  for(let k=j;k<Q.length;k++){
   const c=Q[k],n=a.L+b.L+c.L;if(n>best)break;
   if(which===0?a.L*b.L*c.L<2*M:left*b.L*c.L<M)continue;
   tested++;
   if(!two(a,b,c)||which&&(!two(b,a,c)||!two(c,a,b)))continue;
   if(n<best){best=n;out=[]}
   out.push([a.m,b.m,c.m]);
  }
 }
}
return {which,cap,best,n:out.length,first:out.slice(0,12),tested,all:out};
};
const r0=solve(0,null,66),r1=solve(1,null,67),r2=solve(2,null,88);
const check=(p,m)=>{if(!p)throw Error(m)};
check(r0.all.every(x=>x.join()==="12,96,144")&&r0.n===1&&r0.best===66,"two witnesses");
check(r1.best===67&&JSON.stringify(r1.all)==="[[10,66,161],[66,136,289],[66,288,137],[136,288,67]]","single label in one bank");
check(r2.best===88&&r2.n===469,"single orbit in one bank");
const M=2047,K=(1n<<2047n)-1n;
const O=[0,21,39,95,159,205,381,703,887].map((r,j)=>j?Array.from({length:11},(_,i)=>(r<<i)%M):[0]);
const X=m=>O.flatMap((o,i)=>m>>i&1?o:[]);
const rot=(z,x)=>((z<<BigInt(x))&K)|(z>>BigInt(M-x));
function covers(a,b,c){
  const Z=c.reduce((w,x)=>w|(1n<<BigInt(x)),0n);
  let U=0n,V=0n;
  for(const y of b)U|=rot(Z,y);
  for(const x of a)V|=rot(U,x);
  return V===K;
}
for(const row of r1.all){
  const banks=row.map(X);
  for(const x of new Set(banks.flat()))
    check(covers(...banks.map(b=>b.filter(y=>y!==x))),"global label");
}
const sharedOrbits=r2.all.filter(row=>O.every((_,i)=>covers(...row.map(m=>X(m&~(1<<i))))));
const small=sharedOrbits.filter(row=>row.every(m=>X(m).length<=33));
check(sharedOrbits.length===104&&small.length===101&&small[0].join()==="6,112,280","global orbit");
console.log({two:r0.all,oneLabel:r1.all,oneOrbit:sharedOrbits.length,oneOrbitCap33:small.length});

const obs=(row)=>{
 const reps=Array.from({length:M},()=>[]);
 const [A,B,C]=row.map(X);
 for(const a of A)for(const b of B)for(const c of C)reps[(a+b+c)%M].push([a,b,c]);
 let minimum=Infinity,uniqueFailure=0,essential=new Set(),allTwo=[];
 for(let t=0;t<M;t++){
  const p=reps[t];if(p.length<minimum)minimum=p.length;
  if(p.length===2)allTwo.push(t);
  const dead=[...new Set(p[0])].filter(x=>p.every(q=>q.includes(x)));
  if(dead.length){uniqueFailure++;dead.forEach(x=>essential.add(x))}
 }
 return {minimum,uniqueFailure,essential:essential.size,targetsWithTwo:allTwo.length,witness203:reps[203]};
};
const stats=obs(r0.all[0]);
check(stats.minimum===2&&JSON.stringify(stats.witness203)==="[[312,563,1375],[1796,1126,1375]]","witness 203");
console.log(stats);
```
