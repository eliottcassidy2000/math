const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function root(n){if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function cuberoot(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/3));for(;;){let y=(2n*x+n/(x*x))/3n;if(y>=x)return x;x=y;}}
function replay(table,lo,hi,ax,hasB,custom=null,M=32768){
const Y=100000,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p)=>p===5n?[125n,ax]:[49n,6n]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 if(m===2)return [z*z*S*S+2n*z*S+p+1n,S*S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const mix=custom??(hasB?[[21n*ax,2,0],[150n,1,2],[ax,2,3],[150n,0,2]]:[[21n*ax,2,0],[175n,1,1],[175n,0,1]]); const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m2=joint(2),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}

const flags=[[0,0],[1,0],[0,1],[2,0],[1,1]];
const ceilMass=(mode,p,k)=>{
 if(k===0)return [1n,1n];
 if(mode===0)return [0n,1n];
 if(k===1)return [1n,1n];
 if(mode===3)return [0n,1n];
 if(mode===1)return [1n,p**BigInt(k-1)];
 const [a,b]=acc(p);return [a,b*p**BigInt(k)];
};
const slabs=flags.map(([a,b])=>{
 let V=new Map(), mass=[0n,1n];
 for(const [c,x,y] of mix){
  mass=add(mass,sc(mul(ceilMass(x,5n,a),ceilMass(y,7n,b)),c));
  for(let i=a;i<=E;i++)for(let j=b;j<=E;j++){
   const [n,d]=mul(prob(x,5n,i),prob(y,7n,j));
   const w=W*c*n/(Href*d);if(!w)continue;
   const k=(1+i)*(1+j);V.set(k,(V.get(k)??0n)+w);
  }
 }
 return {V,mass:cd(W*mass[0],Href*mass[1])};
});
const extras=[];
for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a2=0n,a3=0n,H=0n,a0=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a0+=w;a1+=z*w;a2+=z*z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(pp===17){
 extras.push([pp,slabs.map(({V,mass})=>{
  let num=0n,ret=0n;
  for(const [d,w] of V){
   const v=(1000n*BigInt(d)-h*s)*p,after=v+1000n*s;
   num+=w*((after>0n?after:0n)-(v>0n?v:0n));ret+=w;
  }
  if(ret>mass)throw Error("slab mass");
  return cd(num+(mass-ret)*1000n*s,p*c*s);
 })]);
 }
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 const W1=m1-a1,W3=m3-a3,W0=W-a0;
 let val=a<z?a:z;
 if(a2>m2||W0<0n)throw Error("extra moments");
 const v2=cd(1000000n*(m2-a2),4n*h*c*s*s);
 if(v2<val)val=v2;
 if(W1>0n&&4000000n*W3>9n*h*h*s*s*W1){
    const v1=a-root(h*h*W1**3n/(c*c*W3));
    if(v1<val)val=v1;
 }
 if(W0>0n&&8000000000n*W3>27n*h**3n*s**3n*W0){
   const rad=W0*W0*W3, rt=cuberoot(rad), ru=rt**3n===rad?rt:rt+1n;
   const v0=cd(1000n*ru,c*s)-h*W0/c;
   if(v0<val)val=v0;
 }
 T+=cd(H,c*s)+val;
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 if(pp<17)for(const slab of slabs){
  const R=new Map();
  for(const [d,w] of slab.V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
   const k=d*(j+1);R.set(k,(R.get(k)??0n)+w*weights[j]);
  }
  slab.V=new Map([...R].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 }
 m1=cd(m1*(c*s+1000n),c*s);
 m2=cd(m2*(c*s*s+1000n*(3n*p-1n)),c*s*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href,extras,m3};}




const Y=1000000,sieve=new Uint8Array(Y+1),ps=[];
for(let p=2;p<=Y;p++)if(!sieve[p]){ps.push(p);if(p*p<=Y)for(let q=p*p;q<=Y;q+=p)sieve[q]=1;}
const b=BigInt(ps.length-1);if(ps.length!==78498||11n**11n>=b*4n**11n)throw Error("sieve");
const cd=(n,d)=>(n+d-1n)/d;
function extend(m){
 let T=0n;
 for(const pp of ps)if(pp>100000){
  const p=BigInt(pp),s=p-1n;
  T+=cd(4000000000n*m,27n*550n*450n**2n*s**3n);
  m=cd(m*(550n*s**3n+1000n*(7n*p*p-2n*p+1n)),550n*s**3n);
 }
 return T+cd(32n*m*10n,27n*b*b*121n*109n);
}

const cases=[
 [20n,false,[[1n,1,1],[3n,1,0],[1n,0,1]],35n,1n,10n],
 [20n,false,null,6125n,19n,196n],
 [20n,true,null,6125n,337n,3500n],
 [19n,true,null,6125n,13n,140n]
];

const verified=[];
for(let i=0;i<cases.length;i++){
 const [x,cut,m,D,N,L]=cases[i];
 const q=replay({...table,11:300,17:310},300,280,x,cut,m,i===3?32768:8192);
 const t=q.T+extend(q.m3),u=q.extras.find(r=>r[0]===17)[1];
 const g=[u[0],u[1]].map(v=>N*D*q.W-q.Href*(t+v)*L);
 if(g.some(v=>v<=0n))throw Error("nonpositive gap on chart "+i);
 if(i===3&&(g[0]*10000n<=D*L*q.W||g[1]*5000n<=D*L*q.W))
   throw Error("smaller than stated exact margin");
 verified.push([i,String(t),g.map(String),String(D*L*q.W)]);
}
for(const row of verified)console.log(JSON.stringify(row));
