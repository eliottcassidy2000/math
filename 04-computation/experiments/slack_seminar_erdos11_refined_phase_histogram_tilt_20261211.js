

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

const B=6700000000000000n,M=10n**15n, N=2200;
const phi=Array.from({length:N+1},(_,i)=>i);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let j=p;j<=N;j+=p)phi[j]-=phi[j]/p;

function exactCaps(N,P,B){
 const R=Array(N+1).fill(0n);
 for(let t=1;t<=N;t++){let a=(1n<<BigInt(t))-1n;for(let d=1;d<t;d++)if(t%d===0)a/=R[d];R[t]=a;}
 const sp=new Uint32Array(P+1);
 const pow=(k,p)=>{let a=2,r=1;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1;}return r;};
 let factors=0;
 for(let p=2;p<=P;p++)if(!sp[p]){
   if(p*p<=P)for(let j=p*p;j<=P;j+=p)if(!sp[j])sp[j]=p;
   if(p===2)continue;
   let k=p-1,d=k;
   while(k>1){let r=sp[k]||k;while(k%r===0)k/=r;while(d%r===0&&pow(d/r,p)===1)d/=r;}
   if(d>N)continue;
   const q=BigInt(p);
   for(let t=d;t<=N;t*=p)while(R[t]%q===0n){R[t]/=q;factors++;}
 }
 const T=B*B,C=R.map(r=>{let n=0;while(r>=T){r/=T;n++;}return n;});
 return [C,factors];
}
const [caps,removed]=exactCaps(N,10000000,B);
const ts=[];for(let t=2;t<=N;t++)if(caps[t])ts.push([t,gcd(t,L),caps[t]]);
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
 beta+=cv(Q*v**7n,8n*Q**6n*(Q-v));kn[q]=3n*beta;
 if(kn[q]>kd)throw Error("discount");
}
const a=3n,b=5n,sp=a+b,sm=b-a;
const icD=3n*b*sp**3n,icN=(b-a)*3n*sp**3n-2n*a*(3n*sm*sp**2n+sm**3n);
const acc=[];
for(const [id,[rho]] of base){
 let q0=BigInt(rho)*M,q1=0n;
 for(const [g,[low,high]] of ordinary){
  const c=BigInt(grams.get(g).get(id)[1]);q0-=BigInt(low)*c;q1+=BigInt(high)*c;
 }
 const hn=(icD-icN)*q0*5120n-icD*q1*5120n-3n*icD*BigInt(L)*M,hd=icD*BigInt(L)*M*5120n;
 acc.push([id,rho,hn,hd]);
}
const op=ts.map(([t,g,r],j)=>[t,g,BigInt(r),kn[qof[j]],BigInt(L*t)*kd]);

const PA=Array.from({length:6},()=>Array(6).fill(0));let kk=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)PA[i][j]=PA[j][i]=1<<(kk++);
const K15=(1<<15)-1, MC=new Map();
function get(p,b){
 const key=[p,b].join();if(MC.has(key))return MC.get(key);
 let ds=C.map(m=>{let q=0;while(m%p===0){m/=p;q++;}return q;});const memo=new Map();
 function f(ids,t){
  ids=ids.filter(i=>ds[i]>=t);if(ids.length<2)return [0];
  const k=ids.reduce((x,i)=>x|(1<<i),0)+64*t;if(memo.has(k))return memo.get(k);
  const out=new Set,part=[];
  function go(j,cross){
   if(j===ids.length){
    let a=[cross|((t<=b?cross:0)<<15)];
    for(const z of part){const v=f(z,t+1);a=a.flatMap(l=>v.map(r=>l|r));}
    for(const w of a)out.add(w);return;
   }
   let i=ids[j];
   for(let k=0;k<part.length;k++){
    let x=cross;
    for(let l=0;l<part.length;l++)if(l!==k)for(const r of part[l])x|=PA[i][r];
    part[k].push(i);go(j+1,x);part[k].pop();
   }
   if(part.length<p){let x=cross;for(const z of part)for(const r of z)x|=PA[i][r];part.push([i]);go(j+1,x);part.pop();}
  }
  go(0,0);let r=[...out];memo.set(k,r);return r;
 }
 const r=f([0,1,2,3,4,5],1);MC.set(key,r);return r;
}
function profiles(g){
 let rows=[0];
 for(const p of ps){let b=0,k=g;while(k%p===0){k/=p;b++;}let a=new Set;
  for(const x of rows)for(const y of get(p,b))a.add(x|y);rows=[...a];
 }
 return rows;
}

const subp=Array.from({length:64},(_,m)=>{
 let d=1,b=0,sgn=1;for(let i=0;i<6;i++)if(m>>i&1){d=lcm(d,C[i]);sgn=-sgn;for(let j=0;j<i;j++)if(m>>j&1)b|=PA[i][j];}
 return [d,b,sgn];
});
const compact=new Map([...base.keys()].map(id=>{let b=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(id&eb[i][j])b|=PA[i][j];return [id,b]}));
function build(g){
 const K=profiles(g),V=new Map(),H=new Map(),ids=new Map(),spec=[],out=new Map(),direct=new Map();
 for(const x of K){
  const full=x&K15,short=x>>>15;
  let n=V.get(full);
  if(!n){
   n=subp.map(([d,b,s])=>(b&full)?0:s*L/lcm(d,g));
   for(let j=0;j<6;j++)for(let S=0;S<64;S++)if(S>>j&1)n[S]+=n[S^(1<<j)];
   V.set(full,n);
  }
  let h=H.get(short);
  if(!h){
   h=subp.map(([d,b])=>(b&short)?0:g/gcd(g,d));
   for(let j=0;j<6;j++)for(let S=0;S<64;S++)if(!(S>>j&1))h[S]-=h[S|1<<j];
   H.set(short,h);
  }
  let s=new Map(),mass=0,cells=0;
  for(let j=0;j<64;j++)if(h[j]){
   if(h[j]<0||n[j]<0)throw Error("branch");
   cells+=h[j];mass+=h[j]*n[j];
   if(n[j])s.set(g*n[j],(s.get(g*n[j])??0)+h[j]);
  }
  if(cells!==g)throw Error("phase count");
  const pairs=[...s].sort((a,b)=>a[0]-b[0]),key=JSON.stringify(pairs);
  let i=ids.get(key);if(i===undefined){i=spec.length;ids.set(key,i);spec.push(pairs);}
  let z=out.get(full);if(!z){z=new Set;out.set(full,z);}z.add(i);direct.set(x,i);
 }
 if(out.size!==2392)throw Error("full profiles");
 return [spec,out,direct];
}
const HH=new Map([...new Set([...ts.map(x=>x[1]),...ordinary.keys(),1])].map(g=>[g,build(g)]));
console.log({phaseHistGroups:HH.size,phaseHistograms:[...HH].reduce((s,[g,[x]])=>s+x.length,0)});

const T=B*B,QQ=10n**8n;
function log2upper(n,d){
 let j=n.toString(2).length-d.toString(2).length;
 if(n<(d<<BigInt(j)))j--;d<<=BigInt(j);
 const u=n-d,v=n+d,v2=v*v,u2=u*u;
 const den=15n*v**3n*(v2-u2),num=30n*u*v2*(v2-u2)+10n*u**3n*(v2-u2)+6n*u**5n;
 return BigInt(j)*QQ+cv(QQ*1215n*num,842n*den);
}
if((1n<<3322n)<=10n**1000n)throw Error("binary conversion");
const a0=61600n,d0=cv(a0,BigInt(N+1));
const TAIL=cv(QQ*3n*8n*BigInt(N+1)*((1n<<d0)-1n),2n*105n*B);
const HM=op.map(([t,g,k,cf,den])=>{
 const [spec,_]=HH.get(g),b=T*BigInt(g)*den,cache=new Map(),values=[];
 for(const s of spec){
  let z=0n;
  for(const [x,n] of s){
   let e=cache.get(x);
   if(e===undefined){const y=a0*BigInt(x)*cf,u=y/den,rem=y%den;e=((den+rem)<<u)-den;cache.set(x,e);}
   z+=BigInt(n)*e;
  }
  values.push(log2upper(b+BigInt(t)*z,b));
 }
 return values;
});

const mx=ps.map((p,i)=>get(p,i===0?1:0)),branches=[];
for(const a of mx[0])for(const b of mx[1])for(const c of mx[2])for(const d of mx[3])for(const e of mx[4]){
 const f=(a&K15)|b|c|d|e;branches.push([a,b,c,d,e,f]);
}
const idsByFull=new Map(acc.map(([id,rho])=>[compact.get(id),[id,rho]]));
const BK=new Map;
for(const [g,[_s,_out,exact]] of HH){
 const m=ps.map((p,i)=>i===0?(g%4===0?2:g%2===0?1:0):(g%p===0?2:0));
 BK.set(g,branches.map(v=>{
  let s=0;for(let j=0;j<5;j++)if(m[j])s|=m[j]===1?v[j]>>>15:v[j]&K15;
  const idx=exact.get(v[5]|s<<15);if(idx===undefined)throw Error("projection");
  return idx;
 }));
}
let worst=10n**15n,wrec=[];
for(let i=0;i<branches.length;i++){
 const [id,rho]=idsByFull.get(branches[i][5]);let q0=BigInt(rho)*M,q1=0n;
 for(const [g,[low,high]] of ordinary){
  const spec=HH.get(g)[0][BK.get(g)[i]],c=BigInt(spec.at(-1)[0]);
  q0-=BigInt(low)*c;q1+=BigInt(high)*c;
 }
 const hn=(icD-icN)*q0*5120n-icD*q1*5120n-3n*icD*BigInt(L)*M,hd=icD*BigInt(L)*M*5120n;
 let E=a0*QQ*hn/hd-TAIL;
 for(let j=0;j<op.length;j++){
  const [t,g,k]=op[j];E-=k*HM[j][BK.get(g)[i]];
 }
 if(E<worst){worst=E;wrec=[id,rho,branches[i]];}
}
const exponent=worst*1000n/(QQ*3322n);
if(exponent<8426n||removed!==2044||base.size!==2392||branches.length!==5600)throw Error("certificate");
const result={s:Number(a0),E:Number(exponent),fractional:Number(worst)*1000/Number(QQ*3322n),wrec,groups:isQ.size,orders:ts.length,ordinary:ordinary.size,refined:branches.length};
console.log(result);
