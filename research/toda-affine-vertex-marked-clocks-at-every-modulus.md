# Exact period of every named affine Toda vertex at every modulus

[Euler's unmarked clock theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/44d5ffcc007acae980fdcdf93e2ee4182101632f/research/euler-affine-toda-exact-modulus-clock.md) gives exact matrix order Lm modulo m>=2 for the three affine stars. A named vertex need not see that whole clock. Its exact period is d_i m/gcd(m,|a_i|), where the integer arrays are as follows (center first, then arms in stated order, moving outwards):
- (2,3,6): L=30, d=(5,10,15,15,6,15,10,15,30), a=(1,-1,-2,1,-1,2,-1,1,-1).
- (2,4,4): L=12, d=(3,6,4,12,12,4,12,12), a=(1,-1,-1,2,-1,-1,2,-1).
- (3,3,3): L=6, d=(2,3,6,3,6,3,6), a=(1,-1,1,-1,1,-1,1).

Consequently the center has period 5m, 3m, and 2m respectively. For the first and third stars every named period is Lm divided by the vertex's primitive neutral coordinate. The second star has two exceptions: its length-three arms have a midpoint of neutral coordinate 2, but each midpoint has period 12m/gcd(m,2), detecting the full clock at every odd modulus. These exceptions distinguish the finite quotient phase from the integral shear.

## Proof

Let delta be the positive primitive neutral vector with the linear arm profiles, and choose the first tip t of neutral coordinate 1, so Z^V/Z delta is identified integrally by the projection pi(v)=v-v_t delta. Euler's formula is C^L=I+delta eta^t, with eta_i the signed neutral coordinate. Thus the quotient action has period dividing L over every modulus. For each divisor d of L, compute u=C^d e_i-e_i and the gcd h of entries of pi(u). The exact replay below gets only h=0 or h=1. Consequently a quotient return has no accidental extra shortening modulo any m>=2: it occurs only when the projected return is literally zero. The first such divisor is the listed d_i. At that divisor u=a_i delta. Since C fixes delta, after q quotient returns u is exactly q a_i delta. The primitive coordinate gives the stated period including all primes and powers at once.

For any collection of marks its joint period is the lcm of their individual periods. Equivalently the joint loss relative to the full matrix clock is the gcd of their individual losses. For the first affine star, even without the long tip a pair of neutral coordinates 2 and 3 recovers the full clock, and neither one does alone. For the second, a midpoint suffices in odd modulus but neither midpoint substitutes for a tip at even modulus unless joined to a mark whose loss is odd. This is a literal marked-versus-global observable test, not a statement about the interacting Toda or Ising continuum.

## Replay

```js
function marked(ps,L){const adj=[[]],color=[0],delta=[L];const t=ps.reduce((a,b)=>{function g(x,y){return y?g(y,x%y):x}return a*b/g(a,b)},1);delta[0]=t;
for(const p of ps){let last=0;for(let j=1;j<p;j++){const i=adj.length;adj.push([last]);adj[last].push(i);color.push(j%2);delta.push(t*(p-j)/p);last=i;}}
const N=adj.length,tip=delta.indexOf(1);
function c(v){v=v.slice();for(const b of [1,0])for(let i=0;i<N;i++)if(color[i]===b)v[i]=-v[i]+adj[i].reduce((s,j)=>s+v[j],0);return v}
const g=(a,b)=>b?g(b,a%b):Math.abs(a);const norm=delta.map((y,i)=>color[i]?-y:y);
const ds=Array.from({length:L},(_,i)=>i+1).filter(d=>L%d===0);
const rows=adj.map((_,i)=>{const v=adj.map((_,j)=>Number(i===j));let w=v.slice(),opts=[];for(let j=1;j<=L;j++){
w=c(w);if(ds.includes(j)){
const a=w[tip]-v[tip], x=w.map((u,k)=>u-v[k]-a*delta[k]),h=x.reduce((u,v)=>g(u,v),0);
opts.push({d:j,h,a});
}}
if(w.some((x,j)=>x-v[j]!==norm[i]*delta[j]))throw Error("shear");
return {i,delta:delta[i],eta:norm[i],opts};
});
return{L,ps,delta,tip,rows};}
const expected=[
 [[2,3,6],30,[5,10,15,15,6,15,10,15,30],[1,-1,-2,1,-1,2,-1,1,-1]],
 [[2,4,4],12,[3,6,4,12,12,4,12,12],[1,-1,-1,2,-1,-1,2,-1]],
 [[3,3,3],6,[2,3,6,3,6,3,6],[1,-1,1,-1,1,-1,1]]
];
for(const [ps,L,d,a] of expected)for(const {i,opts} of marked(ps,L).rows){
  if(opts.some(x=>x.h!==0&&x.h!==1))throw Error("accidental reduction");
  const j=opts.find(x=>x.h===0);
  if(j.d!==d[i]||j.a!==a[i])throw Error("bad mark");
}
```
