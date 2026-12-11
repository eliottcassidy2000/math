# Erdős #11: independent prime-order families sharpen the density bound

December 11, 2026. This uses [the exact six-row compatibility profiles](shannon_erdos11_exact_core_compatibility_profiles_20261211.md) and the same number-theoretic inputs as [the earlier six-core proof](erdos11_six_core_phase_discount_erdos_20261211.md). The pointwise conjecture is unchanged. The density of exceptional odd integers is **below \(10^{-3825}\)**.

## The overlap is mandatory between different outside primes

Keep the core fixed. Its survivor set \(D\) is a union of classes modulo \(L=49140\), of mass \(\rho\). Let \(\epsilon=0.047340\) be the cap for all remaining ordinary rows. Fix a finite set \(S\) of divisors of \(L\), and write \(V=\sum_{m\in S}\varphi(m)\). A new Wieferich row is special when its order is \(t=mq\) with \(m\in S\) and \(q\) a prime outside \(L\). Here \(q\) is an exponent prime, not the Wieferich prime carrying the row.

In a fixed core survivor class \(x\bmod L\), a special row is either incompatible with that class or removes a single residue of the \(q\)-coordinate. For each \(q\), let \(u_q\) be the union coverage on that coordinate. As before there are at most \(\lfloor(\varphi(t)+1)/105\rfloor\) slots of order \(t\), and \(\varphi(mq)+1=\varphi(m)(q-1)+1\le q\varphi(m)\). Hence \(u_q\le V/105\). Let \(Z(x)\) sum the individual special-row widths on the given class (a compatible row contributes \(1/q\)), so that \(\sum_q u_q\le Z(x)\).

Different \(q\) act on independent CRT coordinates after conditioning on \(x\bmod L\). Therefore the special union has conditional width exactly \(1-\prod_q(1-u_q)\), which is at most \(1-e^{-\beta Z(x)}\), where \(\beta=1+v/2+v^2/(3(1-v))\) and \(v=V/105\). Indeed \(-\log(1-y)\le y+y^2/2+y^3/(3(1-y))\le\beta y\) for \(0\le y\le v<1\). The argument holds for finite or countable row choices, by monotone limits.

Take \(a\in(0,1)\) and use the tangent inequality \(1-e^{-z}\le az+(1-a+a\log a)\). For rational replay replace the intercept by the upper bound
\[
 c=1-a-2a(\xi+\xi^3/3),\qquad \xi=(1-a)/(1+a).
\]
Integration over \(D\) says that special rows together kill at most \(c\rho+\kappa\sum_{\rm special}Y_p\), where \(\kappa=a\beta\) and \(Y_p\) is the individual row measure in \(D\). This retains the restriction to the **same surviving set** while not charging CRT-disjoint coordinates as disjoint sets. Thus complete coverage forces
\[
 \sum_{\rm ordinary\ order}Y_p+\kappa\sum_{\rm special}Y_p
 \ \ge\ (1-c)\rho-\epsilon.
\]
Here “ordinary order” just means the non-special orders of the *new Wieferich rows*. The separate non-Wieferich rows have already been paid for by \(\epsilon\).

For the certificate take \(S=\{1,2,3,4,5,6,7,9\}\), \(V=24\), \(a=3/5\), and hence \(\beta=3223/2835\). In particular \(\kappa<1\), so the expectations of the reweighted independent row measures are each still at most \(\rho/p^2\). Replace the phase caps of the special slots by \(\kappa\) times their original caps. The distinct-row product proof from the preceding note now applies to the lowered threshold \((1-c)\rho-\epsilon\) and the discounted slots. Every one of the 2392 core profiles passes the integer comparison at exponent 3825. The chosen product orders range from 234 to 246. The lowest exponent in the displayed numerical selection is approximately 3825.311, but the proof uses only the final exact integer inequalities.

## Full exact replay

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
const pbig=Array.from({length:N+1},(_,t)=>t>13&&phi[t]===t-1); for(const [V,A,D0] of [[24,3n,5n]]){const eligible=Array.from({length:N+1},(_,t)=>[1,2,3,4,5,6,7,9].some(m=>t%m===0&&pbig[t/m]));
 const dd=D0+A,ee=D0-A,icD=3n*D0*dd**3n,icN=(D0-A)*3n*dd**3n-2n*A*(3n*ee*dd**2n+ee**3n);
 const kn=9669n,kd=14175n;
 const floorH=(rho)=>((icD-icN)*BigInt(rho*scale)-icD*BigInt(eps*L))*M/(icD*BigInt(L)*BigInt(scale));
 let worst=Infinity, chosen=[];
 for(const [id,[rho]] of base){
  const H=floorH(rho),slots=[];
  for(const [t,g,r] of ts){
   const a=grams.get(g).get(id),prime=eligible[t]; if(!a||a[0]!==rho)throw Error("profile");
   const den=BigInt(L*t)*(prime?kd:1n),num=M*BigInt(a[1])*(prime?kn:1n),w=Number((num+den-1n)/den);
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
 const E=3825; if(base.size!==2392 || grams.size!==66)throw Error('profile census');
 for(const [id,rho,H,slots] of chosen){let s=0n,den=1n;for(const w of slots){if(s>=H)throw Error("cap");den*=H-s;s+=BigInt(w);}
 const k=BigInt(slots.length);if((8n*BigInt(rho)*M)**k*10n**BigInt(E)>=(105n*B*BigInt(L))**k*den)throw Error("exp");}
 let summary=[V,String(A)+"/"+String(D0),E,worst,Math.min(...chosen.map(x=>x[3].length)),Math.max(...chosen.map(x=>x[3].length)),chosen.filter(x=>x[4]===worst).map(x=>[x[0],x[1],x[3].length])];
 opt.push(summary);console.log(summary);
}


~~~
