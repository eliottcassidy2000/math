// node staircase-forest-replay.mjs [limit: defaults to 1,000,000]
// For 250,000,000 allow about 65 MB of typed-array storage.
const n=36,E=[],A=Array.from({length:n+1},()=>[]);
for(let x=1;x<=n;x++)for(let y=x+1;y<=n;y++)
 if(Number.isInteger(Math.sqrt(x+y))){E.push([x,y]);A[x].push(y);A[y].push(x);}
const key=(x,y)=>Math.min(x,y)*64+Math.max(x,y), p=[1],v=new Uint8Array(n+1);
v[1]=1;
const type={},special=[];
function calc(){
 const cycle=new Set(p.map((x,i)=>key(x,p[(i+1)%n])));
 const par=Array.from({length:n+1},(_,i)=>i);
 const root=x=>x===par[x]?x:par[x]=root(par[x]);
 for(const [x,y] of E)if(!cycle.has(key(x,y)))par[root(x)]=root(y);
 const R=[...new Set(p.map(root))]; if(R.length!==15)throw Error("not a forest");
 const dims=[];
 for(let ph=0;ph<2;ph++){
   const B=new Map(R.map(r=>[r,[]]));
   for(let j=0;j<36;j+=2){
    const a=root(p[(j+ph)%n]),b=root(p[(j+ph+1)%n]);B.get(a).push([b,1]);B.get(b).push([a,2]);
   }
   const pot=new Map();let c=0,bad=false;
   for(const r of R)if(!pot.has(r)){
    c++;const q=[r];pot.set(r,0);
    for(let i=0;i<q.length;i++)for(const [s,w] of B.get(q[i])){
      const z=(pot.get(q[i])+w)%3;
      if(!pot.has(s)){pot.set(s,z);q.push(s)}else if(pot.get(s)!==z)bad=true;
    }
   }
   dims.push((3+c)+"/"+(3+c-Number(bad)));
   if(!bad)special.push({cycle:[...p],ph,components:[0,1,2].map(i=>R.filter(r=>pot.get(r)===i).length),vertices:[0,1,2].map(i=>p.filter(x=>pot.get(root(x))===i).length)});
 }
 const t=dims.sort().join(",");type[t]=(type[t]??0)+1;
}
function walk(x){
 if(p.length===n){if(A[x].includes(1)&&p[1]<x)calc();return;}
 for(const y of A[x])if(!v[y]){v[y]=1;p.push(y);walk(y);p.pop();v[y]=0;}
}
walk(1);
console.log({edges:E.length,type,special});
const N=Number(process.argv[2]??1_000_000);
if(!Number.isInteger(N)||N<0||N>500_000_000)throw Error("limit out of range");
function seq(d){const a=[0];let t=1;for(let i=1;t<=N;i++){a.push(t);t=t*(i+d)/i;}return a;}
const V=Object.fromEntries([2,3,6,18,36].map(d=>[d,seq(d)]));
const len=(N>>>5)+1, a=new Uint32Array(len), c=new Uint32Array(len);
for(const t of V[3])for(const u of V[2]){const n=t+u;if(n>N)break;a[n>>>5]|=1<<(n&31);}
for(const d of V[6]){
 const q=d>>>5,r=d&31;
 if(!r){for(let j=0;j<len-q;j++)c[j+q]|=a[j];}
 else{
  for(let j=0;j<len-q-1;j++){const x=a[j];c[j+q]|=x<<r;c[j+q+1]|=x>>>(32-r);}
  c[len-1]|=a[len-q-1]<<r;
 }
}
const [O,P]=[18,36].map(d=>V[d].slice(1)),B=O.flatMap(i=>P.map(j=>i+j));
const get=n=>n>=0&&(c[n>>>5]>>>(n&31)&1);
const miss={base:0,with18:0,with36:0,five:0};
for(let i=0;i<len;i++){
 let m=(~c[i])>>>0;
 while(m){
  const b=m&-m,t=(i<<5)+31-Math.clz32(b);m=(m^b)>>>0;if(t>N)break;
  miss.base++;const e=O.some(s=>get(t-s)),f=P.some(s=>get(t-s));
  if(!e)miss.with18++;if(!f)miss.with36++;
  if(!e&&!f&&!B.some(s=>get(t-s)))miss.five++;
 }
}
console.log({N,lengths:Object.fromEntries(Object.entries(V).map(([d,a])=>[d,a.length])),miss});
