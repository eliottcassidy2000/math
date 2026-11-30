const assert=require('node:assert/strict');
const add=(m,e,c)=>m.set(e,(m.get(e)||0n)+c),one=()=>new Map([[0,1n]]);
function generic(n,edges) {
 const U=Array(n).fill(0),D=Array(n).fill(0);
 for(const [a,b] of edges)U[a]|=1<<b;
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(U[i]>>k&1)U[i]|=U[k];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(U[i]>>j&1)D[j]|=1<<i;
 const pc=t=>{let k=0;while(t){t&=t-1;k++;}return k;};
 const c2=x=>x*(x-1)/2;
 const K=-U.reduce((a,u,i)=>{const v=pc(u),w=pc(D[i]);return a+v+c2(v)+c2(w)-v*w},0);
 const a=new Map([[0,one()]]);let adds=0,edgesSeen=0;
 for(let S=0;S<1<<n;S++)if(a.has(S))for(let v=0;v<n;v++)if(!(S>>v&1)&&!(D[v]&~S)){
  let R=S|1<<v, m=a.get(R);if(!m)a.set(R,m=new Map());
  for(const [e,c] of a.get(S)){add(m,e-pc(S)*(pc(U[v])-pc(D[v])),c);adds++;}edgesSeen++;
 }
 const out=new Map([...a.get((1<<n)-1)].map(([e,c])=>[e+K,c]));
 // Independent direct enumerator on extensions and all ordered triples.
 let expected=new Map(),L=[];
 function go(S){if(L.length===n){let b=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
   if((U[L[i]]>>L[k]&1)&&!(U[L[i]]>>L[j]&1)&&!(U[L[j]]>>L[k]&1))b++;
  add(expected,b,1n);return;}
 for(let v=0;v<n;v++)if(!(S>>v&1)&&!(D[v]&~S)){L.push(v);go(S|1<<v);L.pop();}
 }go(0);
 equal(out,expected);return {out,adds,edgesSeen};
}
function grid(p,q,i,j) {
 let prev=[],states=0,arcs=0,adds=0,peak=0;
 for(let u=0;u<=p;u++){const row=[];
 for(let v=0;v<=q;v++){
  if(u<i&&v>=j)continue;
  let m=new Map();row[v]=m;states++;
  if(u+v===0){m.set(0,1n);continue;}
  if(u>0&&prev[v]){
   const h=u<=i?j-1:q,t=Math.min(v,h),k=t*(h-t);
   arcs++;for(const [d,c] of prev[v]){add(m,d+k,c);adds++;}
  }
  if(v>0&&row[v-1]){
   const r=v>=j?i:0,t=Math.max(0,u-r),k=t*(p-r-t);
   arcs++;for(const [d,c] of row[v-1]){add(m,d+k,c);adds++;}
  }
  peak=Math.max(peak,m.size);
 }prev=row;}
 return {out:prev[q],states,arcs,adds,peak};
}
function equal(f,g){
 assert.equal(f.size,g.size);for(const [k,v] of f)assert.equal(v,g.get(k));
}
function chainEdges(p,q,i,j){
 const a=[];for(let t=0;t<p+q-1;t++)if(t!==p-1)a.push([t,t+1]);a.push([i-1,p+j-1]);return a;
}
function fsum(m){return [...m.values()].reduce((a,b)=>a+b,0n);}
function convolve(a,b){let c=new Map();for(const [i,x] of a)for(const [j,y] of b)add(c,i+j,x*y);return c;}
function packed(a,b){
 const W=(fsum(a)*fsum(b)).toString(2).length;
 const encode=m=>[...m].reduce((z,[k,v])=>z+(v<<BigInt(k*W)),0n);
 let x=encode(a)*encode(b),mask=(1n<<BigInt(W))-1n,k=0,out=new Map();
 while(x){const v=x&mask;if(v)out.set(k,v);x>>=BigInt(W);k++;}
 return out;
}
function closed(p,q,i,j){
 const f=new Map();
 function visit(k,lo,x){
 if(k===p+1){add(f,x,1n);return;}
 const w=p+1-2*k+(k<=i?q-j+1:0);
 for(let t=lo;t<=(k<=i?j-1:q);t++)visit(k+1,t,x-t*w+t*(q-t)-i*Math.max(0,t-j+1));
 }visit(1,0,0);return f;
}
let checked=0;
for(let p=2;p<=5;p++)for(let q=2;q<=5;q++)for(let i=1;i<p;i++)for(let j=2;j<=q;j++){
 const f=generic(p+q,chainEdges(p,q,i,j)).out,h=grid(p,q,i,j);
 equal(f,h.out);equal(f,closed(p,q,i,j));assert.equal(h.states,(p+1)*(q+1)-i*(q-j+1));
 const other=grid(3,3,2,2).out;equal(convolve(f,other),packed(f,other));checked++;
}
let masks=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let s=0;s<1<<E.length;s++){generic(n,E.filter((_,i)=>s>>i&1));masks++;}
}
console.log('direct exact controls (bridged families / arbitrary acyclic edge masks)',checked,masks);
for(let p of [3,4,6,10,16,20,24,32]){
 const h=grid(p,p,1+Math.floor(p/2),1+Math.floor(p/2)),r=[...h.out].sort((a,b)=>a[0]-b[0]);
 if(p%2===0&&p>=6)assert.equal(r[1][0],3*(p/2)-3);
 console.log('n / total / states / transitions / coefficient additions / peak node support / final support / least positive defect / max defect',
 2*p,String(fsum(h.out)),h.states,h.arcs,h.adds,h.peak,r.length,r[1]?.[0],r.at(-1)[0]);
}
