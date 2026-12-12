# Joint fast-switching and fast-noise Rule 30: exact CLT variance and its peak

The [seven-state occupation generator](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924) and [three limiting regimes](https://github.com/eliottcassidy2000/math/commit/14839dac896cf4636dff20e741c5db39141214f2) give a fourth regime: increase true switching and noise together. Use the stationary critical occupation Y_{kappa,lambda}. For fixed r=lambda/kappa>0,
```
sqrt(kappa) (Y_(kappa,r*kappa)−mu(r))  ->  Normal(0,v(r)).
```
The mean rises strictly from zero to 7/18, but the variance is not monotone. It has exactly one maximum at r=0.11231718956... with v=0.73636563167... in units of true-switch time. At faster noise the mean keeps rising while the scaled fluctuations shrink, down to 73/324.

## Generator computation

Put Q=T−I+r(F−I) from the cited seven-state table, let pi be its stationary row, let f be the reward column minus its stationary mean, and solve −Qg=f with g_6=0 (index from zero). Then
```
mu=pi*reward,       v=2 sum_i pi_i f_i g_i.
```
Indeed the stationary integrated covariance yields v as the integral of 2< f,exp(tQ)f >_pi. Equivalently the Poisson equation turns the centered occupation into a bounded endpoint term plus a martingale with asymptotic bracket rate v. The finite irreducible chain gives the ergodic bracket limit and bounded jumps, hence the CLT. Scaling Q by kappa is equivalent to observing Q for kappa time units.

The rational formulas below list coefficients in increasing powers of r. They follow by Cramer's rule over Z[r], scaling Q by 3 and the reward by 3 before determinants.
```
mu numerator: 0,51,159,158,49
mu denominator: 18,180,450,414,126
v numerator: 0,8316,108351,619890,2070876,4521361,6825356,7325081,5628522,3051148,1114463,246813,25039
v denominator: 324,9720,121500,832356,3491424,9564480,17775288,22829364,20284668,12242988,4790016,1095444,111132
```
All coefficients of the mean derivative numerator are positive:
```
918,5724,14202,18180,12456,4032,378
```
The variance derivative numerator has four positive coefficients, followed by eighteen negative coefficients:
```
2694384,70211448,645310800,890771904,-34262666928,-382469550624,-2292290482176,-9415151098920,-28740540250656,-67836513661056,-126590521776336,-189174074598936,-227856069727632,-221541995627856,-173345105728080,-108280184836752,-53241719940288,-20147565982824,-5660455557456,-1111670764344,-136177596576,-7830582984
```
Each denominator is positive on r>0. Descartes' rule and the signs at zero and infinity give exactly one positive variance critical point, a maximum. The small-r slope is 77/3, agreeing with the second raw moment of the sparse mark law after expanding its Laplace transform. The large-r leading coefficient ratio 25039/111132 is 73/324, the three-state fast-noise limiting variance.

## Exact replay

```js
const run=()=>{const Z=[0n],O=[1n],trim=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a;},gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const plus=(a,b,s=1n)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+s*(b[i]??0n)));const sc=(a,t)=>a.map(x=>x*t);const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return trim(c);};const zero=a=>a.length===1&&a[0]===0n;
const pp=a=>{const d=a.reduce(gcd,0n);return d? a.map(x=>x/d*(a.at(-1)>0n?1n:-1n)):Z;};
function rem(a,b){a=a.slice();while(!zero(a)&&a.length>=b.length){const j=a.length-b.length;a=pp(plus(sc(a,b.at(-1)),[...Array(j).fill(0n),...sc(b,a.at(-1))],-1n));}return a;}
function pg(a,b){while(!zero(b)){[a,b]=[b,rem(a,b)];}return pp(a);}
function div(a,b){const q=Array(a.length-b.length+1).fill(0n);a=a.slice();while(!zero(a)){let j=a.length-b.length,k=a.at(-1)/b.at(-1);if(j<0||a.at(-1)%b.at(-1))throw Error("div");q[j]=k;a=plus(a,[...Array(j).fill(0n),...sc(b,k)],-1n);}return trim(q);}
function reduce(a,b){const g=pg(a,b);a=div(a,g);b=div(b,g);const c=[...a,...b].reduce(gcd,0n)*(b.at(-1)<0n?-1n:1n);return [a.map(x=>x/c),b.map(x=>x/c)];}
const gen=r=>{const T=[[0,0,0,0,1,0,0],[0,0,0,0,0,1,0],[0,0,0,0,0,0,1],[0,0,0,0,1,0,0],[1/3,0,0,2/3,0,0,0],[0,1/3,1/3,1/3,0,0,0],[0,1/3,1/3,1/3,0,0,0]];const F=[[0,1,0,0,0,0,0],[0,1,0,0,0,0,0],[0,0,0,1,0,0,0],[0,0,0,1,0,0,0],[0,0,0,0,0,1/3,2/3],[0,0,0,0,2/3,0,1/3],[0,0,0,0,1/3,2/3,0]];const Q=T.map((w,i)=>w.map((x,j)=>x+r*F[i][j]-(i===j?1+r:0)));function solve(a,b){const M=a.map((w,i)=>[...w,b[i]]);for(let i=0;i<7;i++){let p=i;for(let k=i+1;k<7;k++)if(Math.abs(M[k][i])>Math.abs(M[p][i]))p=k;[M[p],M[i]]=[M[i],M[p]];const z=M[i][i];M[i]=M[i].map(x=>x/z);for(let k=0;k<7;k++)if(k!==i){const t=M[k][i];M[k]=M[k].map((x,j)=>x-t*M[i][j]);}}return M.map(w=>w[7]);}const pi=solve(Q.map((w,i)=>i===6?Array(7).fill(1):w.map((_,j)=>Q[j][i])),[0,0,0,0,0,0,1]);const h=[0,1,1,0,0,2/3,2/3],mu=h.reduce((a,x,i)=>a+x*pi[i],0),q=h.map(x=>x-mu);const g=solve(Q.map((w,i)=>i===6?pi:w.map(x=>-x)),q.map((x,i)=>i===6?0:x));return [mu,q.reduce((a,x,i)=>a+2*x*pi[i]*g[i],0),pi];};const data=gen.toString();const t0=data.indexOf("const T="),t1=data.indexOf("const Q=");const [T,F]=eval("(()=>{"+data.slice(t0,t1)+"return [T,F];})()");
const Q=T.map((w,i)=>w.map((x,j)=>trim([BigInt(Math.round(3*x))-(i===j?3n:0n),BigInt(Math.round(3*F[i][j]))-(i===j?3n:0n)])));
const det=m=>{const c=new Map();function f(mask){if(!mask)return O;if(c.has(mask))return c.get(mask);const k=m.length-mask.toString(2).replaceAll("0","").length;let z=Z,s=1n;for(let j=0;j<m.length;j++)if(mask>>j&1){z=plus(z,mul(m[k][j],f(mask^(1<<j))),s);s=-s;}c.set(mask,z);return z;}return f((1<<m.length)-1);};
const repl=(M,k,b)=>M.map((w,i)=>w.map((x,j)=>j===k?b[i]:x));
const A=Q.map((w,i)=>i===6?Array(7).fill(O):w.map((_,j)=>Q[j][i])),D=det(A),P=Array.from({length:7},(_,i)=>det(repl(A,i,[Z,Z,Z,Z,Z,Z,O])));const u=[0n,3n,3n,0n,0n,2n,2n],S=P.reduce((a,x,i)=>plus(a,sc(x,u[i])),Z);const v=u.map(x=>plus(sc(D,x),S,-1n));const B=Q.map((w,i)=>i===6?[Z,Z,Z,Z,Z,Z,O]:w.map(x=>sc(x,-1n))),BD=det(B),G=Array.from({length:7},(_,i)=>det(repl(B,i,[...v.slice(0,6),Z])));const num=P.reduce((a,x,i)=>plus(a,mul(mul(x,v[i]),G[i])),Z);const [m,n]=reduce(S,sc(D,3n)),[a,b]=reduce(sc(num,2n),sc(mul(mul(mul(D,D),D),BD),3n));const dif=a=>trim(a.slice(1).map((x,i)=>x*BigInt(i+1)));const dp=(a,b)=>plus(mul(dif(a),b),mul(a,dif(b)),-1n);
return {mean:[m,n].map(w=>w.map(String)),variance:[a,b].map(w=>w.map(String)),dmean:dp(m,n).map(String),dvar:dp(a,b).map(String)};};
console.log(run());
```

This is a limit within the stationary critical chain, not a simultaneous lattice-limit error bound for all microscopic Rule 30 scalings. The lower-noise moment match explicitly keeps the zero mark in the compound-Poisson transform.
