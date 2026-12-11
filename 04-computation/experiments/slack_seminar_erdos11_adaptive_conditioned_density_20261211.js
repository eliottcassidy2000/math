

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



const prime=Array.from({length:N+1},(_,q)=>q>13&&phi[q]===q-1);
const root=Array(N+1).fill(0);
for(let q=17;q<=N;q++)if(prime[q])for(let w=q;w<=N;w*=q)root[w]=q;
const used=new Int32Array(N+1),qof=new Int16Array(ts.length);
for(let j=0;j<ts.length;j++){
 const [t,g,many]=ts[j],x=t/g,q=root[x];if(!q)continue;
 const add=many*(q*q/x);
 if(5*(used[q]+add)<=q*q){used[q]+=add;qof[j]=q;}
}
const isQ=new Set(Array.from(qof).filter(Boolean));
const P0=2**20, spf=new Int32Array(P0);for(let p=2;p<P0;p++)if(!spf[p]){spf[p]=p;for(let j=p*p;j<P0;j+=p)if(!spf[j])spf[j]=p;}
function pow(a,k,p){let z=1;for(;k;k=Math.floor(k/2),a=a*a%p)if(k%2)z=z*a%p;return z;}
function ord(p){let h=p-1,x=h;while(x>1){let q=spf[x];while(x%q===0)x/=q;while(h%q===0&&pow(2,h/q,p)===1)h/=q;}return h;}
const ordinary=new Map();
for(let p=3;p<P0;p+=2)if(spf[p]===p&&![3,5,7,13,1093,3511].includes(p)){
 const h=ord(p),g=gcd(p*h,L);let dep=isQ.has(p);
 for(let x=h;x>1;){let q=spf[x];if(isQ.has(q))dep=true;while(x%q===0)x/=q;}
 const cap=Number((M+BigInt(p*h)-1n)/BigInt(p*h)),T=ordinary.get(g)??[0,0];T[dep?1:0]+=cap;ordinary.set(g,T);
}
for(const g of ordinary.keys())if(!grams.has(g))grams.set(g,gcap(g));

const Q=10n**12n,cv=(a,b)=>(a+b-1n)/b,vq=Array(N+1).fill(0n);
for(let j=0;j<ts.length;j++)if(qof[j]){
 const [t,g,c]=ts[j];vq[qof[j]]+=cv(Q*BigInt(c),BigInt(t/g));
}
const kn=Array(N+1).fill(5n*Q),kd=5n*Q;
for(let q=17;q<=N;q++)if(vq[q]){
 const v=vq[q];if(v>=Q)throw Error("family cap");
 let beta=Q;
 for(let j=1;j<=6;j++)beta+=cv(Q*v**BigInt(j),BigInt(j+1)*Q**BigInt(j));
 beta+=cv(Q*v**7n,8n*Q**6n*(Q-v));
 kn[q]=3n*beta;
 if(kn[q]>kd)throw Error("discount");
}
const a=3n,b=5n,sp=a+b,sm=b-a;
const icD=3n*b*sp**3n,icN=(b-a)*3n*sp**3n-2n*a*(3n*sm*sp**2n+sm**3n);
let chosen=[],worst=Infinity,idx=null;
for(const [id,[rho]] of base){
 let q0=BigInt(rho)*M,q1=0n;
 for(const [g,[low,high]] of ordinary){
  const c=BigInt(grams.get(g).get(id)[1]);q0-=BigInt(low)*c;q1+=BigInt(high)*c;
 }
 const H=((icD-icN)*q0*5120n-icD*q1*5120n-3n*icD*BigInt(L)*M)/(icD*BigInt(L)*5120n);
 const slots=[];
 for(let j=0;j<ts.length;j++){
  const [t,g,r]=ts[j],c=BigInt(grams.get(g).get(id)[1]);
  const w=Number(cv(M*c*kn[qof[j]],BigInt(L*t)*kd));
  for(let i=0;i<r;i++)slots.push(w);
 }
 slots.sort((a,b)=>b-a);
 let side=0,val=0,k=0,best=0,bestk=0;
 const c0=Math.log10(105*Number(B)*L/(8*rho));
 for(const w of slots){
  const gap=Number(H)-side;if(gap<=0||BigInt(w)*BigInt(N+1)<M)break;
  side+=w;val+=c0+Math.log10(gap/Number(M));k++;
  if(val>best){best=val;bestk=k;}
 }
 if(!bestk||BigInt(slots[bestk-1])*BigInt(N+1)<M)throw Error("slot tail");
 chosen.push([id,rho,H,slots.slice(0,bestk)]);
 if(best<worst){worst=best;idx=id;}
}
const E=4104, ten=10n**BigInt(E); text({worst,idx});
if(base.size!==2392)throw Error("profile count");
for(const [id,rho,H,slots] of chosen){
 let s=0n,den=1n;for(const w of slots){if(s>=H)throw Error("cap");den*=H-s;s+=BigInt(w);}
 const k=BigInt(slots.length);
 if((8n*BigInt(rho)*M)**k*ten>=(105n*B*BigInt(L))**k*den)throw Error([id,k.toString(),E]);
}
const stats={E,worst,idx,slots:[Math.min(...chosen.map(x=>x[3].length)),Math.max(...chosen.map(x=>x[3].length))],ordinary:ordinary.size,groups:isQ.size};
text(stats);store("E11exactstat",stats);
