// Exact F5 elimination, retaining original separate slot caps.
const LOW = Number(process.argv[2] || 113);
const HI = Number(process.argv[3] || 119);
const CAP = Number(process.argv[4] || 75);
if(LOW<113 || HI>150 || LOW>HI) throw Error("Expected 113 <= LOW <= HI <= 150");
function run(D=100,H=75,cap=D,p=5,e=2,carry=true){
const w=[1,1,p,p,p*p,p*p,2*p*p],k=w.map(v=>Math.floor(D/v)+1),s=[1];for(let i=1;i<7;i++)s.push(s[i-1]*k[i-1]);const de=n=>s.map((a,i)=>Math.floor(n/a)%k[i]),en=v=>v.reduce((a,b,i)=>a+b*s[i],0);
const mod=a=>(a%p+p)%p;
const add=(m,k,v)=>{let z=(m.get(k)||0)+v;if(z)m.set(k,z);else m.delete(k)};
const ad=(m,k,v)=>{let z=mod((m.get(k)||0)+v);if(z)m.set(k,z);else m.delete(k)};
const mul=(a,b,f=ad)=>{const c=new Map;for(const[i,v]of a)for(const[j,u]of b)f(c,i+j,v*u);return c};
const pow=(a,n,f=ad)=>{let r=new Map([[0,1]]);while(n--)r=mul(r,a,f);return r};
const raw=(i)=>new Map([[s[i],1]]);
const sum=(a,b,j=1,f=ad)=>{const c=new Map(a);for(const [i,v]of b)f(c,i,j*v);return c};
const S0=sum(raw(0),raw(1));let S1=sum(raw(2),raw(3)),S2=sum(raw(4),raw(5));
if(carry){
for(let i=1,b=1;i<p;i++){b=b*(p+1-i)/i;add(S1,i*s[0]+(p-i)*s[1],-b/p);}
let n=sum(sum(pow(raw(0),p*p,add),pow(raw(1),p*p,add),1,add),pow(S0,p*p,add),-1,add);
let r=sum(sum(pow(raw(2),p,add),pow(raw(3),p,add),1,add),pow(S1,p,add),-1,add);
n=sum(n,r,p,add);
for(const[i,v]of n){if(v%(p*p))throw Error("bad numerator");ad(S2,i,v/(p*p));}
}
S1=new Map([...S1].map(([i,v])=>[i,mod(v)]).filter(x=>x[1]));
const inv=a=>[0,1,3,2,4][a];
const c=mod((e-1)*inv(2*e));
const X=[S0,S1,S2,sum(mul(pow(S0,p*p),S2),pow(S1,2*p),-c)];
const Y=[raw(1),raw(3),raw(5),sum(mul(pow(raw(1),p*p),raw(5)),pow(raw(3),2*p),-c)];
const sw=[1,p,p*p,2*p*p],rw=[e,(e-1)*p,(e-2)*p*p,(2*e-1)*p*p];
const bp=Q=>Q.map((r,i)=>{const a=[new Map([[0,1]])];for(let j=1;j<=Math.floor(D/sw[i]);j++)a.push(mul(a.at(-1),r));return a});
const xp=bp(X),yp=bp(Y);
const tab=Array.from({length:D+1},()=>[]);
for(let i=0;i*sw[3]<=cap;i++)for(let j=0;j*sw[2]+i*sw[3]<=cap;j++)for(let b=0;b<2*p&&b*p+j*sw[2]+i*sw[3]<=cap;b++)for(let a=0;a+b*p+j*sw[2]+i*sw[3]<=cap;a++){
 const d=a+b*p+j*sw[2]+i*sw[3];if(a*rw[0]+b*rw[1]+j*rw[2]+i*rw[3]>=H)tab[d].push([a,b,j,i]);}
const expand=(P,x)=>x.reduce((r,a,i)=>mul(r,P[i][a]),new Map([[0,1]]));
const xc=tab.map(t=>t.map(x=>expand(xp,x))),yc=tab.map(t=>t.map(x=>expand(yp,x)));
function restrict(P){let r=new Map; for(const [i,v]of P){
 const [a,b,u,z,j,k,_]=de(i);const n=Math.floor(u/(2*p)),base=i-n*2*p*s[2];let f=mod(v* (inv(c)**n));
 for(let m=0,bin=1;m<=n;m++){
 const o=m*rw[3]+(a+(n-m)*p*p)*e+(u%(2*p))*rw[1]+(j+n-m)*rw[2];
 if(o<H)ad(r,base+m*s[6]+(n-m)*(p*p*s[0]+s[4]),f*bin*(m%2?-1:1));bin=bin*(n-m)/(m+1);
 }}return r;}
let out=[],witness=null;
for(let d=LOW;d<=D;d++){const bank=new Map, cols=[];let n=0;
 for(let l=0;l<=d;l++)for(let i=0;i<xc[l].length;i++)for(let j=0;j<yc[d-l].length;j++){
 let f=restrict(mul(xc[l][i],yc[d-l][j]));let v=new Map([[n,1]]);cols.push([tab[l][i],tab[d-l][j]]);n++;
 while(f.size){let key=-1;for(const a of f.keys())if(a>key)key=a;const val=f.get(key);
 if(!bank.has(key)){bank.set(key,[f,v]);break;}
 const [g,u]=bank.get(key),q=mod(-val*inv(g.get(key)));for(const[i,j]of g)ad(f,i,q*j);for(const[i,j]of u)ad(v,i,q*j);}
 if(!f.size&&witness===null)witness={d,terms:[...v].map(([i,c])=>[cols[i],c])};
 }
 if(n)out.push([d,n,n-bank.size]);
}return {out,witness};}
const r=run(HI,75,CAP);
const expected=[[113,2590,0],[114,2760,0],[115,2956,0],[116,3113,0],[117,3270,0],[118,3455,0],[119,3594,0]].filter(([d])=>d>=LOW&&d<=HI);
if(CAP===75&&HI<=119&&JSON.stringify(r.out)!==JSON.stringify(expected))throw Error("rank regression");
console.log(r.out);
