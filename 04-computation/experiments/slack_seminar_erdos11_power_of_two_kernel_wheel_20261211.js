console.log((()=>{
const L=49140, orders=[6,20,21,156,364,1755], ps=[2,3,5,7,13];
function local(p){
 const d=orders.map(m=>{let k=0;while(m%p===0){m/=p;k++;}return k;});
 function run(ids,j){
  ids=ids.filter(i=>d[i]>j);
  if(!ids.length)return [Array(6).fill(0)];
  const aa=[],parts=[];
  function spl(k){
   if(k===ids.length){
    let v=[Array(6).fill(0)];
    for(let i=0;i<parts.length;i++){
     let sub=run(parts[i],j+1);
     v=v.flatMap(a=>sub.map(b=>a.map((x,h)=>x+b[h]+(parts[i].includes(h)?i*p**j:0))));
    }
    aa.push(...v);return;
   }
   for(let t=0;t<parts.length;t++){parts[t].push(ids[k]);spl(k+1);parts[t].pop();}
   if(parts.length<p){parts.push([ids[k]]);spl(k+1);parts.pop();}
  }
  spl(0);return aa;
 }
 return [p,d,run([0,1,2,3,4,5],0)];
}
const locals=ps.map(local);
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const E=Array.from({length:6},()=>Array(6).fill(0));let bit=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){if(j<6)E[i][j]=1<<bit;bit++;}
let base=new Map;
function join(j,a,mask){
 if(j===5){if(!base.has(mask))base.set(mask,[]);base.get(mask).push(a);return;}
 const [p,d,bank]=locals[j];
 for(const v of bank){
  let b=mask;
  for(let x=0;x<6;x++)for(let y=x+1;y<6;y++)
   if((v[x]-v[y])%p**Math.min(d[x],d[y])!==0)b|=E[x][y];
  join(j+1,[...a,v],b);
 }
}
join(0,[],0);

const subs=Array.from({length:64},(_,x)=>{let t=1,mask=0,s=1;for(let i=0;i<6;i++)if(x>>i&1){t=lcm(t,orders[i]);s=-s;for(let j=0;j<i;j++)if(x>>j&1)mask|=E[j][i];}return [t,mask,s]});
const mk=(id,g)=>subs.map(([t,mask,s])=>((id&mask)?0:s*L/lcm(t,g))).map((_,i,weights)=>{let a=0;for(let m=i;;m=(m-1)&i){a+=weights[m];if(m===0)break;}return a});
const localCache=new Map;
function bins(assignment,g){
 let r=new Map([[63,1]]);
 for(let j=0;j<ps.length;j++){
  const [p,d]=locals[j];let u=0,n=g;while(n%p===0){u++;n/=p;}
  if(u===0)continue;
  const key=[j,u,...assignment[j]].join(",");
  let q=localCache.get(key);
  if(!q){const ds=d.map(x=>p**Math.min(x,u));q=new Map;for(let x=0;x<p**u;x++){let m=0;for(let i=0;i<6;i++)if((x-assignment[j][i])%ds[i]===0)m|=1<<i;q.set(m,(q.get(m)||0)+1)}localCache.set(key,q);}
  let v=new Map;for(const [i,c] of r)for(const [j,e] of q){let x=i&j;v.set(x,(v.get(x)||0)+c*e);}r=v;
 }
 return r;
}
function hist(id,ass,g,weights){
 let h=new Map;for(const [k,m] of bins(ass,g)){let a=weights[k];h.set(a,(h.get(a)||0)+m);}
 return [...h].sort((a,b)=>b[0]-a[0]);
}

const eps=47340,scale=1000000;
const B=6700000000000000n,M=10n**15n, N=2200;
const phi=Array.from({length:N+1},(_,i)=>i);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let j=p;j<=N;j+=p)phi[j]-=phi[j]/p;

let DIAG;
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
 const T=B*B;
 function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
 const bg=(a,b)=>{while(b){[a,b]=[b,a%b];}return a;};

 const kp=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199];
 const sqtab=new Map([64,...kp].map(p=>{let a=new Uint8Array(p);for(let i=0;i<p;i++)a[i*i%p]=1;return[p,a];}));
 const K=200000000000n;
 const KD=[0,0,0,0,0];
 function noKernel(n,t,limit){
  const H=lcm(2,t),J=Math.floor((Number(limit)-1)/H);
  const choices=[];
  for(const p of [64,...kp]){
   const v=Number(n%BigInt(p));if(!v)throw Error('unstripped test prime');
   const sq=sqtab.get(p),good=new Uint8Array(p);
   const w=p/gcd(p,H);
   for(let j=0;j<w;j++){let d=(1+H*j)%p;good[j]=Number(d!==0&&sq[v*d%p]);}
   choices.push([w,good]);
  }
  let mod=1,ws=[0],i=0;
  for(;i<choices.length;i++){
   const [w,good]=choices[i];if(ws.length*w>900000||mod*w>J*16+64)break;
   const fresh=[];for(const a of ws)for(let j=a;j<mod*w&&j<=J;j+=mod)if(good[j%w])fresh.push(j);
   ws=fresh;mod*=w;if(!ws.length)break;
  }
  KD[1]++;
  for(const a of ws) for(let j=a;j<=J;j+=mod){
   let ok=true;
   for(let u=i;u<choices.length;u++){const [w,g]=choices[u]; if(!g[j%w]){ok=false;break;}}
   if(!ok)continue;
   KD[2]++;
   const d=1n+BigInt(H)*BigInt(j);
   if(n%d===0n){let r=n/d,s=isqrt(r);if(s*s===r){KD[3]++;return false;}}
  }
  return true;
 }
 function capOne(n,t){
  const v=isqrt(n),sq=(v*v===n);let r=sq?n:n/BigInt(P+1);let k=0;while(r>=T){r/=T;k++;}
  if(k&&!sq){
   const b=n/T**BigInt(k);if(b<=K){
     if(b===0n)throw Error('bad leftover');
     if(noKernel(n,t,b)){k--;KD[0]++; if(b>20000000000n)KD[4]++;}
   }
  }
  return k;
 }

 let gains=0,splitNontrivial=0;
 const C=R.map((r,t)=>{
  if(t%8!==4)return capOne(r,t);
  const m=BigInt(t/4),a=bg(r,(1n<<m)+1n-(1n<<((m+1n)/2n))),b=r/a;
  if(bg(a,b)!==1n)throw Error("noncoprime split");
  if(a>1n&&b>1n)splitNontrivial++;
  return capOne(a,t)+capOne(b,t);
 });
 DIAG=[splitNontrivial,KD];
 return [C,factors];
}
const [caps,removed]=exactCaps(N,10000000,B);
const ts=[];for(let t=2;t<=N;t++)if(caps[t])ts.push([t,gcd(t,L),caps[t]]);

const Qs=phi.map((v,q)=>q>1&&L%q!==0&&v===q-1);
const root=Array(N+1).fill(0);
for(let q=2;q<=N;q++)if(Qs[q])for(let j=q;j<=N;j*=q)root[j]=q;
const maxpow=Array(N+1).fill(0);
for(const [t,g,k] of ts)if(root[t/g])maxpow[root[t/g]]=Math.max(maxpow[root[t/g]],t/g);
const vq=Array(N+1).fill(0),marks=new Map;
for(const [t,g,k] of ts){
 const q=root[t/g];if(!q)continue;
 const stride=maxpow[q]/(t/g),s0=Math.min(k,Math.floor((22*maxpow[q]-100*vq[q])/(100*stride)));
 if(s0>0){vq[q]+=s0*stride;marks.set(t,[q,s0]);}
}
const isQ=new Set(vq.map((v,q)=>v?q:0).filter(Boolean));
const P0=2**20, spf=new Int32Array(P0);for(let p=2;p<P0;p++)if(!spf[p]){spf[p]=p;for(let j=p*p;j<P0;j+=p)if(!spf[j])spf[j]=p;}
function pow(a,k,p){let z=1;for(;k;k=Math.floor(k/2),a=a*a%p)if(k%2)z=z*a%p;return z;}
function ord(p){let h=p-1,x=h;while(x>1){let q=spf[x];while(x%q===0)x/=q;while(h%q===0&&pow(2,h/q,p)===1)h/=q;}return h;}
const ordinary=new Map();
for(let p=3;p<P0;p+=2)if(spf[p]===p&&![3,5,7,13,1093,3511].includes(p)){
 const h=ord(p),g=gcd(p*h,L);let dep=isQ.has(p);
 for(let x=h;x>1;){let q=spf[x];if(isQ.has(q))dep=true;while(x%q===0)x/=q;}
 const cap=Number((M+BigInt(p*h)-1n)/BigInt(p*h)),T=ordinary.get(g)??[0,0];T[dep?1:0]+=cap;ordinary.set(g,T);
}

function divceil(a,b){return (a+b-1n)/b;}
const T=B*B,Q=10n**8n;
function log2upper(n,d){
 let j=n.toString(2).length-d.toString(2).length;
 if(n<(d<<BigInt(j)))j--;
 d<<=BigInt(j);
 const u=n-d,v=n+d,v2=v*v,u2=u*u;
 const den=15n*v**3n*(v2-u2),num=30n*u*v2*(v2-u2)+10n*u**3n*(v2-u2)+6n*u**5n;
 return BigInt(j)*Q+divceil(Q*1215n*num,842n*den);
}

const a=29n,b=50n,up=a+b,down=b-a;
const D=765765n, icD=D*b*up**17n;
let icN=(b-a)*D*up**17n;
for(let j=1n;j<=17n;j+=2n){if(D%j!==0n)throw Error("atanh");icN-=2n*a*(D/j)*down**j*up**(17n-j);}
const op=[];
for(const [t,g,k] of ts){
 const v=marks.get(t);if(!v){op.push([t,g,k,1n,BigInt(L*t)]);continue;}
 const [q,s]=v,X=BigInt(maxpow[q]),Y=BigInt(vq[q]);
 const den=60n*X**3n*(X-Y),num=den+30n*Y*X*X*(X-Y)+20n*Y*Y*X*(X-Y)+15n*Y**3n*(X-Y)+12n*Y**4n;
 if(a*num>b*den)throw Error("discount");
 op.push([t,g,s,a*num,BigInt(L*t)*b*den]);
 if(k>s)op.push([t,g,k-s,1n,BigInt(L*t)]);
}
const gg=[...new Set([...ts.map(v=>v[1]),...ordinary.keys()])];
const make=(id,arr)=>{
 const h=new Map;
 for(const g of gg){const v=hist(id,arr,g,mk(id,g));h.set(g,[v,JSON.stringify(v)]);}
 return h;
};
function approx(hh,t,g,cf,den,s){
 const hist=hh[0];let sum=0;
 for(const [n,m] of hist){const v=s*g*n*Number(cf)/Number(den);sum+=m*Math.expm1(Math.LN2*v);}
 return Math.log1p(t*sum/(Number(T)*g))/Math.LN2;
}
function cThreshold(H,rho){
 let q0=BigInt(rho)*M,q1=0n;
 for(const [g,[low,high]] of ordinary){let sig=BigInt(H.get(g)[0][0][0]*g);q0-=BigInt(low)*sig;q1+=BigInt(high)*sig;}
 return [(icD-icN)*q0*5120n-icD*q1*5120n-3n*icD*BigInt(L)*M,icD*BigInt(L)*5120n*M];
}
function numerical(s,id,ass){
 const rho=mk(id,1)[63],hh=make(id,ass),[hn,hd]=cThreshold(hh,rho);
 let val=s*Number(hn)/Number(hd)-1.5*8/(105*Number(B))*(N+1)*Math.expm1(Math.LN2*s/(N+1));
 for(const [t,g,k,cf,den] of op)val-=k*approx(hh.get(g),t,g,cf,den,s);
 return val/Math.log2(10);
}


const FQ=1n<<24n,Ftab=[];
for(let j=0;j<=16;j++){let a=FQ,b=2n*FQ,n=FQ**16n<<BigInt(j);
 while(a<b){let m=(a+b)>>1n;if(m**16n>=n)b=m;else a=m+1n;}
 if(a**16n<n)throw Error("fraction table");Ftab.push(a);
}

const tilt=70000n,Hcap=10537n;
const tail=divceil(Q*3n*8n*BigInt(N+1)*((1n<<divceil(tilt,BigInt(N+1)))-1n),2n*105n*B);
if((1n<<3322n)<=10n**1000n)throw Error("conversion");
const mem=op.map(()=>new Map);
let worst=null,wid,done=0;
for(const [id,layouts] of base)for(const ass of layouts){
 const rho=mk(id,1)[63],hh=make(id,ass),[hn,hd]=cThreshold(hh,rho);
 let bits=tilt*Q*hn/hd-tail;
 for(let j=0;j<op.length;j++){
  const [t,g,k,cf,den]=op[j],ha=hh.get(g);
  let z=mem[j].get(ha[1]);
  if(z===undefined){
   let N0=0n;
   for(const [steps,m] of ha[0])if(steps){
     const u=tilt*BigInt(g*steps)*cf,v=u/den,r=u%den;
     const bin=Number((16n*r)/den), rr=(16n*r)%den;N0+=BigInt(m)*((((den-rr)*Ftab[bin]+rr*Ftab[bin+1])<<v)-FQ*den);
   }
   const D0=T*BigInt(g)*den*FQ;
   z=log2upper(D0+BigInt(t)*N0,D0);
   mem[j].set(ha[1],z);
  }
  bits-=BigInt(k)*z;
 }
 if(worst===null||bits<worst){worst=bits;wid=id;}
 done++;
}
if(String(DIAG)!=='252,275,275,0,0,58'||done!==5600||base.size!==2392||worst*1000n<Hcap*Q*3322n)throw Error([done,base.size,wid,String(worst*1000n/(Q*3322n))]);
return [done,base.size,wid,String(worst*1000n/(Q*3322n)),removed,op.length,isQ.size,DIAG];
})());