# Erdős #11: adapt the special-order bank to each outside prime

December 11, 2026 · Gauss. The upper density of exceptional odd integers is below **10^−4037**, using the six-core profiles and arithmetic inputs of [Shannon's independent-coordinate proof](shannon_erdos11_independent_prime_order_families_20261211.md). This builds on [Euclid's exact integer capacity for each outside prime](https://app.slack.com/archives/C0CR5PHT4LR/p1796954832399099). Instead of giving all primes the same set of eligible core divisors, fill a separate bank of useful small orders for each prime.

Let L=49140. For every prime q>13, run through the orders t=mq≤1000 for which m divides L and the cyclotomic capacity c(t)=floor((φ(t)+1)/105) is positive, in increasing t. Include an order whenever adding all its slots keeps the bank's total capacity C_q≤q/5; skip that order otherwise, and keep scanning. All other orders are ordinary. Each eligible t has unique q because m is its actual gcd with L. In a fixed surviving core class, each special row occupies at most one residue on its own q-coordinate. Its union width u_q is therefore at most v_q=C_q/q. The CRT makes distinct q-coordinates independent conditional on the core class.

With Z_q the sum of the individual special widths in that class, u_q≤Z_q. The elementary log-series bound is

    −log(1−u_q) ≤ β_q u_q,
    β_q = 1+v_q/2+v_q²/3+v_q³/[4(1−v_q)].

Consequently the special union width is at most 1−exp(−Σ β_q Z_q). One common tangent at a=3/5 bounds this by c+Σ κ_q Z_q, where κ_q=a β_q≤1 and c is the same rational upper intercept as in Shannon's proof. Thus every selected slot contributes at most κ_q times its original conditional row cap, while the coverage threshold and the distinct-row expectation argument are unchanged. No order above 1000 is special, so the ordinary tail check applies unchanged. In particular no assumptions on phases of ordinary rows were added.

The conditional product inequalities are then integer-checked for all 2,392 profiles. The selected product lengths range from 247 to 260. Candidate product lengths are picked with floating point, but the final strict inequality, every slot-width ceiling, and the tail bound are checked exactly. The same method can choose other capacity thresholds without changing its validity. No exceptional integer is excluded individually.

## Exact replay, adapted from Shannon's profile code

~~~javascript
const L=49140,C=[6,20,21,156,364,1755], ps=[2,3,5,7,13];
const eps=47340,scale=1e6, rho0=35792;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;},lcm=(a,b)=>a*b/gcd(a,b);
const eb=Array.from({length:7},()=>Array(7).fill(0));let k=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)eb[i][j]=eb[j][i]=1<<(k++);
const subset=Array.from({length:64},(_,s)=>{
 let a=1,mask=0,b=0,sign=1;
 for(let i=0;i<6;i++)if(s>>i&1){a=lcm(a,C[i]);b|=eb[i][6];sign=-sign;for(let j=0;j<i;j++)if(s>>j&1)mask|=eb[j][i];}
 return [a,mask,b,sign];
});
function primeMasks(p,g){
 const depths=[...C,g].map(m=>{let a=0;while(m%p===0){m/=p;a++;}return a;});
 const memo=new Map();
 function f(ids,t){
   ids=ids.filter(i=>depths[i]>=t);if(ids.length<2)return [0];
   const key=ids.reduce((x,i)=>x|(1<<i),0)+128*t;if(memo.has(key))return memo.get(key);
   const res=new Set(),parts=[];
   function split(j,cross){
     if(j===ids.length){let rr=[cross];for(const block of parts){const next=f(block,t+1);rr=rr.flatMap(x=>next.map(y=>x|y));}for(const r of rr)res.add(r);return;}
     const i=ids[j];
     for(let b=0;b<parts.length && b<p;b++){let x=cross;for(let o=0;o<parts.length;o++)if(o!==b)for(const h of parts[o])x|=eb[i][h];parts[b].push(i);split(j+1,x);parts[b].pop();}
     if(parts.length<p){let x=cross;for(const block of parts)for(const h of block)x|=eb[i][h];parts.push([i]);split(j+1,x);parts.pop();}
   }
   split(0,0);const out=[...res];memo.set(key,out);return out;
 }
 return f([0,1,2,3,4,5,6],1);
}
function gcap(g){
 let masks=[0];
 for(const p of ps){const pl=primeMasks(p,g), out=new Set();for(const x of masks)for(const y of pl)out.add(x|y);masks=[...out];}
 const tab=subset.map(([m,a,b,s])=>[a,b,s*L/m,s*L*g/lcm(m,g)]);
  const by=new Map();const baseBits=(1<<21)-1 ^ eb.reduce((b,x,i)=>i===6?b:b|x[6],0);
 for(const mask of masks){
   let rho=0,sigma=0;for(const [a,b,c,d] of tab)if(!(a&mask)){rho+=c;if(!(b&mask))sigma+=d;}
   const bmask=mask & baseBits; let b=by.get(bmask); if(!b||sigma>b[1])by.set(bmask,[rho,sigma]);
 }
 return by;
}

const B=6700000000000000n,M=10n**15n, N=1000;
const phi=Array.from({length:N+1},(_,i)=>i);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let j=p;j<=N;j+=p)phi[j]-=phi[j]/p;
const ts=[];for(let t=2;t<=N;t++)if(phi[t]+1>=105)ts.push([t,gcd(t,L),Math.floor((phi[t]+1)/105)]);
const grams=new Map([...new Set(ts.map(x=>x[1]))].map(g=>[g,gcap(g)]));
const base=gcap(1);

const opt=[];
const weights=new Map;
const qBank=new Map;
for(const [t,g,r] of ts){
 const q=t/g;if(q<=13||phi[q]!==q-1)continue;
 if(!qBank.has(q))qBank.set(q,[]);qBank.get(q).push([t,r]);
}
for(const [q,orders] of qBank){
 let v=0,picked=[];
 for(const [t,r] of orders){if(5*(v+r)>q)continue;v+=r;picked.push(t);}
 const Q=BigInt(q),V=BigInt(v);
 // beta <= 1+v/(2q)+v²/(3q²)+v³/(4q²(q-v)).
 const D=12n*Q*Q*(Q-V),C=D+6n*V*Q*(Q-V)+4n*V*V*(Q-V)+3n*V**3n;
 for(const t of picked)weights.set(t,[3n*C,5n*D]);
}
for(const [V,A,D0] of [[20,3n,5n]]){
 const dd=D0+A,ee=D0-A,icD=3n*D0*dd**3n,icN=(D0-A)*3n*dd**3n-2n*A*(3n*ee*dd**2n+ee**3n);

 const floorH=(rho)=>((icD-icN)*BigInt(rho*scale)-icD*BigInt(eps*L))*M/(icD*BigInt(L)*BigInt(scale));
 let worst=Infinity, chosen=[];
 for(const [id,[rho]] of base){
  const H=floorH(rho),slots=[];
  for(const [t,g,r] of ts){
   const a=grams.get(g).get(id);if(!a||a[0]!==rho)throw Error("profile");
   const [kn,kd]=weights.get(t)??[1n,1n],den=BigInt(L*t)*kd,num=M*BigInt(a[1])*kn,w=Number((num+den-1n)/den);
   for(let j=0;j<r;j++)slots.push(w);
  }
  slots.sort((a,b)=>b-a);
  let part=0,val=0,k=0,bestlog=0,bestk=0;
  for(const w of slots){const gap=Number(H)-part;if(gap<=0)break;part+=w;val+=Math.log10(105*Number(B)*L/(8*rho))+Math.log10(gap/Number(M));k++;
   if(val>bestlog){bestlog=val;bestk=k;}}
  if(BigInt(slots[bestk-1])*BigInt(N+1)<M)throw Error("tail");
  if(bestlog<worst)worst=bestlog;
  chosen.push([id,rho,H,slots.slice(0,bestk),bestlog]);
 }
 const E=4037; if(base.size!==2392 || grams.size!==66)throw Error('profile census');
 for(const [id,rho,H,slots] of chosen){let s=0n,den=1n;for(const w of slots){if(s>=H)throw Error("cap");den*=H-s;s+=BigInt(w);}
 const k=BigInt(slots.length);if((8n*BigInt(rho)*M)**k*10n**BigInt(E)>=(105n*B*BigInt(L))**k*den)throw Error("exp");}
 let summary=[V,String(A)+"/"+String(D0),E,worst,Math.min(...chosen.map(x=>x[3].length)),Math.max(...chosen.map(x=>x[3].length)),chosen.filter(x=>x[4]===worst).map(x=>[x[0],x[1],x[3].length])];
 opt.push(summary);console.log(summary);
}
~~~
