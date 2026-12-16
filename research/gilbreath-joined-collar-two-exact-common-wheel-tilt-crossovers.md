# Two rare-event crossovers for joined Gilbreath collars on the same wheel

Apply the [exact tilted coverage theorem](https://github.com/eliottcassidy2000/math/blob/af8f3994721fe7638b86ddef868f84c6ee204304/research/gilbreath-wheel-alias-large-deviations-and-central-signed-gap.md) to the [two joined fixtures](https://github.com/eliottcassidy2000/math/blob/3797fac23b8a73c17964214f08aa944cf16b70ab/research/gilbreath-joined-collars-eventual-robust-primorial-laws.md). Write C for A→B at spacing 228 and D for B→A at spacing 192. Each fixture has 18 protected endpoints and 30 marked holes in the collars; the intervening space is not designated. Condition on endpoint survival on the same growing CRT wheel. Beyond 149 every prime can hit at most one tagged offset, and the two laws are identical there. Set λ=Σ_(149<p≤X) 1/(p−18).

At redundancy R~θλ, there are **two unique crossovers** with exact rational brackets **0.95278<θ₋<0.95279** and **1.42959<θ₊<1.42960**.

- Below θ₋, C has the smaller failure probability to leading order. From θ₋ to 1, D has the smaller failure probability.
- Between 1 and θ₊, D has the larger rare success probability. Above θ₊, C has the larger rare success probability.
- In the central window (R−λ)/√λ→t, C's success probability minus D's, multiplied by √λ, tends to
```
−[1482027504247710378336680551 / 19996051897661853163326616440] · φ(t) · [1−Φ(t)]^29.
```
At the two crossover points, the leading ratios equal one; no next-order sign is asserted. This is distinct from comparing optimal certificates, where the two wheels are different. No assertion about actual prime occurrences is made.

## Exact proof

For θ>1 the common-tail theorem compares the normalized generating functions for the *sum of early hit counts*, evaluated at θ. The factors at primes with identical strike-count tables cancel first. Let R(z) be the resulting difference numerator, normalized by the two positive endpoint survival counts. After z=1+t the constant is zero and the nonzero coefficients have eight negatives followed by 49 positives. Descartes' rule gives at most one positive root of R(1+t)/t. Exact signs at the rational bracket give existence and the ranking everywhere.

For θ<1, the common-tail theorem compares failure through the sum of the 30 marginal early-hit polynomials. Let S(z) be the resulting difference numerator. Substitute z=1/(1+t) and multiply by (1+t)^deg S. The nonzero coefficients have two positives followed by 26 negatives; the constant is again zero. Thus there is exactly one crossover by Descartes and the exact bracket signs. The Gaussian comparison instead differentiates the total-hit generating functions at one; the common-tail theorem multiplies the mean difference by φ(t)[1−Φ(t)]^29. Integer arithmetic below gives the displayed fraction.

## Replay
```js
{
const P=[];for(let p=2;p<=149;p++)if(P.every(q=>p%q))P.push(p);P.splice(0,2);
function geom(w){let E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);return [E,Array.from({length:35},(_,i)=>2*i+2).filter(x=>x%3!==2&&!E.includes(x))];}
function table(x,y,d){let A=geom(x),B=geom(y);return P.map(p=>{
 let E=new Set(A[0].concat(B[0].map(x=>x+d)).map(x=>x%p)),H=A[1].concat(B[1].map(x=>x+d)).map(x=>x%p);
 let c=[];for(let r=0;r<p;r++)if(!E.has(r)){let n=H.filter(x=>x===r).length;c[n]=(c[n]||0)+1;}return [p,Array.from(c,x=>x||0)];
});}
const a=table("1212221","1222121",228),b=table("1222121","1212221",192);
const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
const mul=(a,b)=>{let z=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=BigInt(x)*BigInt(y)));return z;};
const sum=a=>a.reduce((x,y)=>x+BigInt(y),0n),der=a=>a.slice(1).map((x,i)=>x*BigInt(i+1));
const minus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)-(b[i]??0n));
const A=a.filter((x,i)=>!same(x,b[i])),B=b.filter((x,i)=>!same(x,a[i]));
const u=A.map(x=>x[1]).reduce(mul,[1n]),v=B.map(x=>x[1]).reduce(mul,[1n]);
const s=(a,x)=>a.map(t=>t*x),g=minus(s(u,sum(v)),s(v,sum(u)));
const pgcd=(a,b)=>b?pgcd(b,a%b):a;
const mu=sum(der(u))*sum(v)-sum(der(v))*sum(u), Z=sum(u)*sum(v),G=pgcd(mu<0n?-mu:mu,Z);
const val=(a,x)=>a.reduceRight((t,d)=>t*x+Number(d),0);
let sh=[0n];for(let i=g.length-1;i>=0;i--){sh=mul(sh,[1,1]);sh[0]+=g[i];}
const h=sh.map((v,i)=>[i,Math.sign(Number(v))]).filter(x=>x[1]);
const check=(x,y)=>g.reduce((s,c,i)=>s+c*BigInt(x)**BigInt(i)*BigInt(y)**BigInt(g.length-i-1),0n);
if(check(142959,100000)>=0n||check(142960,100000)<=0n)throw Error('upper bracket');
if(sh.filter(x=>x).map(x=>x>0n?'+':'-').join('')!=='-'.repeat(8)+'+'.repeat(49))throw Error('upper signs');
if(mu*19996051897661853163326616440n!==-1482027504247710378336680551n*Z)throw Error('center');
}
{
const P=[];for(let p=2;p<=149;p++)if(P.every(q=>p%q))P.push(p);P.splice(0,2);
function geom(w){let E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);return [E,Array.from({length:35},(_,i)=>2*i+2).filter(x=>x%3!==2&&!E.includes(x))];}
function h(w,v,d){let A=geom(w),B=geom(v),E=A[0].concat(B[0].map(x=>x+d)),H=A[1].concat(B[1].map(x=>x+d));let G=P.map(p=>[p,new Set(E.map(x=>x%p))]);let Z=G.reduce((t,[p,S])=>t*BigInt(p-S.size),1n);
 let U=Array(G.length+1).fill(0n);
 for(const x of H){let T=[1n];for(const [p,S] of G){const b=+!S.has(x%p);T=mul(T,[p-S.size-b,b]);}T.forEach((v,i)=>U[i]+=v);}
 return [U,Z];}
const mul=(a,b)=>{let z=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=BigInt(x)*BigInt(y)));return z;};
const [A,za]=h("1212221","1222121",228),[B,zb]=h("1222121","1212221",192);
const F=A.map((x,i)=>x*zb-B[i]*za);
const H=F.reduceRight((Q,x)=>x?Q+1:Q,0);while(!F.at(-1))F.pop();
function shift(l){let y=[0n];for(let i=l.length-1;i>=0;i--){y=mul(y,[1,1]);y[0]+=l[i];}return y;}
const D=shift(F.slice().reverse());D.pop();
const s=(a,x)=>a.reduceRight((y,k)=>y*x+Number(k),0);
function at(x,y){return F.reduce((a,c,i)=>a+c*BigInt(x)**BigInt(i)*BigInt(y)**BigInt(F.length-i-1),0n);}
if(D.filter(x=>x).map(x=>x>0n?'+':'-').join('')!=='++'+'-'.repeat(26)||at(95278,100000)>=0n||at(95279,100000)<=0n)throw Error('lower');
}
```
