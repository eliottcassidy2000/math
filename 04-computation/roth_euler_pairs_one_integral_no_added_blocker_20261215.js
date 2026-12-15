
const mod=(a,p)=>(a%p+p)%p;
function mul(a,b,p){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return p?c.map(x=>mod(x,p)):c;}
function evalp(a,t,p,k=0){let r=0n;for(let i=a.length-1;i>=0;i--)r=mod(r*t+a[i]*BigInt(i)**BigInt(k),p);return r;}
function eg(a,b){if(!b)return [a<0n?-a:a,a<0n?-1n:1n,0n];const [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y];}
function repair(f){
const d=f.length-1,u=f.findIndex(x=>x),w=f.findLastIndex(x=>x)-u,g=f.slice(u,u+w+1);
const E=g.flatMap((c,e)=>c?[e]:[]),m=E.length;
const proj=E.map(a=>E.filter(e=>e!==a));
const B=E.map((a,i)=>Array.from({length:m},(_,j)=>g.map((c,e)=>c*proj[i].reduce((p,k)=>mul(p,[BigInt(e-k),1n]),[1n])[j])));
const k=E.map((a,i)=>B[i][0][a]);
const Q=[];
for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(E[a]+u<=1&&E[b]+u>=d-1)Q.push([a,b,BigInt(E[b]-E[a])*k[a]*k[b]]);
if(!Q.length)return;
const top=Math.max(...Q.map(([a,b])=>E[b]));
let coeff=[],G=0n;for(const [a,b,c] of Q){const [g,x,y]=eg(G,c);coeff=coeff.map(z=>z*x);coeff.push(y);G=g;}
const A=Array.from({length:m},()=>Array(2*w+1).fill(0n));
Q.forEach(([a,b,c],i)=>{for(let j=1;j<m;j++)for(let e=0;e<=w;e++){
 A[j][e+top-E[b]]+=coeff[i]*k[a]*B[b][j][e];
 A[j][e+top-E[a]]-=coeff[i]*k[b]*B[a][j][e];
}});
return {A,G,top,Q};
}
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
function gdeg(a,b,p){a=trim(a);b=trim(b);while(b.length){const v=eg(b.at(-1),p)[1];for(let i=a.length-1;i>=b.length-1;i--){const q=mod(a[i]*v,p);for(let j=0;j<b.length;j++)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-q*b[j],p);}const z=trim(a);a=b;b=z;}return a.length-1;}
let runs=0,roots=0,drop=0,state=27179;
const rng=n=>(state=(Math.imul(state,1664525)+1013904223)>>>0)%n;
const jobs=[[11n,13n,1n,2n,13n,11n]];
for(let i=0;i<140;i++){const f=Array.from({length:4+rng(5)},()=>BigInt(rng(35)-17));if(!f[0])f[0]=1n;if(!f.at(-1))f[f.length-1]=1n;jobs.push(f);}
for(const f of jobs){const {A,G,top,Q}=repair(f);
 for(const p of [11n,13n,17n,19n,23n,29n]){
 const fp=f.map(c=>mod(c,p));const d=f.length-1;if(fp[d]===0n&&fp[d-1]===0n)continue;
 if(gdeg([...fp],fp.slice(1).map((c,i)=>mod(c*BigInt(i+1),p)),p)>0)continue;
 if(!mod(G,p))throw Error("lost common mark");if(Q.some(a=>!mod(a[2],p)))drop++;
 const ps=p*p;let g=[1n];for(let j=0;j<Number(p);j++)g=mul(g,f,ps);
 const H=g.map((c,i)=>{const z=mod((i%Number(p)===0?f[i/Number(p)]:0n)-c,ps);if(z%p)throw Error("bad carry");return z/p;});
 for(let t=1n;t<p;t++){
 const v=evalp(f,t,p);let out=evalp(H,t,p,1);for(let i=1;i<A.length;i++)out+=evalp(A[i],t,p)*evalp(H,t,p,i+1);
 const want=v?-v*G*t**BigInt(top):evalp(f,t,p,1);if(mod(out-want,p))throw Error("failed derivative");
 runs++;if(!v)roots++;
 }
 }
}
console.log(JSON.stringify({runs,roots,drop}));
