const assert=require('node:assert/strict');
function front(k){
 const b=1<<k,m=b-1;
 const one=(x,a)=>((((x<<2)^((x<<1)|x))|a)^(a<<1))&m;
 const step=(z,a)=>one(z>>k,a)*b+one(z&m,1-a);
 let z=0,rand=3141592653;for(let i=0;i<1024;i++){rand=(Math.imul(rand,1664525)+1013904223)>>>0;z=step(z,rand>>>31);}
 const q=[z],ids=new Map([[z,0]]);
 for(let i=0;i<q.length;i++)for(const a of [0,1]){const w=step(q[i],a);if(!ids.has(w)){ids.set(w,q.length);q.push(w);}}
 const ns=q.map(w=>[ids.get(step(w,0)),ids.get(step(w,1))]);
 return {k,q,ns};
}function law(k){
const {q,ns}=front(k),n=q.length;
let A=Array.from({length:n},(_,i)=>Array.from({length:n+1},(_,j)=>i===j?2n:0n));
for(let i=0;i<n;i++)for(const j of ns[i])A[j][i]--;
A[n-1].fill(0n);A[n-1][n-1]=A[n-1][n]=1n;
let pre=1n;
for(let j=0;j<n-1;j++){const p=A[j][j];if(!p)throw Error("pivot");for(let i=j+1;i<n;i++){const x=A[i][j];for(let k=j+1;k<=n;k++){const z=A[i][k]*p-x*A[j][k];if(z%pre)throw Error("div");A[i][k]=z/pre;}A[i][j]=0n;}pre=p;}
const d=A[n-1][n-1];let z=Array(n).fill(0n);for(let i=n-1;i>=0;i--){let t=A[i][n]*d;for(let j=i+1;j<n;j++)t-=A[i][j]*z[j];if(t%A[i][i])throw Error("noninteger");z[i]=t/A[i][i];}
for(let j=0;j<n;j++){let s=0n;for(let i=0;i<n;i++)for(const l of ns[i])if(l===j)s+=z[i];if(s!==2n*z[j]||!z[j])throw Error("balance");}
let H=new Map(),g=(a,b)=>b?g(b,a%b):a, D=0n;for(let i=0;i<n;i++){const h=(q[i]>>k)^(q[i]&((1<<k)-1));H.set(h,(H.get(h)??0n)+z[i]);D+=z[i];}
let s=[...H].sort((a,b)=>a[0]-b[0]),h=s.reduce((r,x)=>g(r,x[1]),D);
return {k,n,D:(D/h).toString(),h:s.map(([x,y])=>[["1",...Array.from({length:k},(_,j)=>(x>>j)&1)].join(""),(y/h).toString()])};
}
for(const [k,n,den,size] of [[4,10,"3",3],[5,28,"9",5],[6,60,"72",10],[7,150,"1800",18]]){
 const z=law(k),H=new Map(z.h);assert.equal(z.n,n);assert.equal(z.D,den);assert.equal(H.size,size);
 for(const [w,p] of H)if(w[4]==="0")assert.equal(H.get(w.slice(0,3)+(w[3]==="0"?"1":"0")+w.slice(4)),p);
 console.log(z);
}
