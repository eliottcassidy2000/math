
function solveCover(R){
 const p=[], pins=new Map, ids=R.map(row=>row.map(S=>{
   const A=S.filter(x=>x<=3);if(!A.length)throw Error("empty cap-three screen");
   const i=p.length;p.push(A[0]&1);if(A.length===1)pins.set(i,A[0]>>1);return i;
 }));
 const lin=[],and=[], left=new Map;
 for(let t=1;t<ids.length;t++)for(let j=0;j<ids[t].length;j++){
 const a=ids[t-1][j], b=ids[t-1][j+1], c=ids[t][j];
 if(p[a]===p[b])lin.push([a,b,c]);else{
 const [u,v]=p[a]?[a,b]:[b,a];and.push([u,v,c]);
 if(!pins.has(u)&&!pins.has(v)){if(!left.has(u))left.set(u,new Set());left.get(u).add(v);}
 }}
 const matched=new Map;
 function aug(u,seen){for(const v of left.get(u)){if(seen.has(v))continue;seen.add(v);if(!matched.has(v)||aug(matched.get(v),seen)){matched.set(v,u);return true;}}return false;}
 for(const u of left.keys())aug(u,new Set());
 const inverse=new Map([...matched].map(([v,u])=>[u,v]));
 const L=new Set, V=new Set, todo=[...left.keys()].filter(u=>!inverse.has(u));
 for(let j=0;j<todo.length;j++){const u=todo[j];if(L.has(u))continue;L.add(u);
 for(const v of left.get(u))if(inverse.get(u)!==v&&!V.has(v)){V.add(v);if(matched.has(v))todo.push(matched.get(v));}}
 const C=[...[...left.keys()].filter(u=>!L.has(u)),...V];
 if(C.length!==matched.size)throw Error("cover not minimum");
 if(C.length>9)return {a:null,cover:C.length};
 const answers=new Set, K=p.length, mark=ids.at(-1)[0], bit=i=>1n<<BigInt(i);
 function test(){
  const B=Array(K).fill(0n);
  function insert(vars,rhs){let x=vars.reduce((z,i)=>z^bit(i),rhs?bit(K):0n);for(let i=0;i<K;i++)if(x&bit(i)){if(B[i])x^=B[i];else{B[i]=x;return true;}}return x===0n;}
  for(const [i,z] of pins)if(!insert([i],z))return;
  for(const row of lin)if(!insert(row,0))return;
  for(const [u,v,c] of and){
   if(pins.has(u)){if(!pins.get(u)){if(!insert([c],0))return;}else if(!insert([c,v],1))return;}
   else if(pins.has(v)){if(pins.get(v)){if(!insert([c],0))return;}else if(!insert([c,u],0))return;}
   else throw Error("uncovered");
  }
  for(const y of [0,1]){const old=B.slice();if(insert([mark],y))answers.add(p[mark]+2*y);for(let i=0;i<K;i++)B[i]=old[i];}
 }
 function rec(j){if(j===C.length){test();return;}const v=C[j];for(const b of [0,1]){pins.set(v,b);rec(j+1);}pins.delete(v);}
 rec(0);return {a:[...answers].sort((a,b)=>a-b),cover:C.length};
}

function triple(R){
 let B=[];const w=3;for(let i=0;i<=R[0].length-w;i++)B.push(R[0][i].flatMap(x=>R[0][i+1].flatMap(y=>R[0][i+2].map(z=>[x,y,z]))));
 for(let t=1;t<R.length;t++){
 const n=R[t].length;
 B=B.map((T,i)=>T.filter(v=>v.slice(1).every((q,j)=>R[t][i+j].includes(Math.abs(q-v[j])))));
 for(let i=1;i<B.length;i++){const ok=new Set(B[i-1].map(v=>v.slice(1).join()));B[i]=B[i].filter(v=>ok.has(v.slice(0,-1).join()));}
 for(let i=B.length-2;i>=0;i--){const ok=new Set(B[i+1].map(v=>v.slice(0,-1).join()));B[i]=B[i].filter(v=>ok.has(v.slice(1).join()));}
 if(B.length===1){
 for(let u=t;u<R.length;u++)B[0]=B[0].map(v=>v.slice(1).map((a,j)=>Math.abs(a-v[j]))).filter(v=>v.every((a,j)=>R[u][j].includes(a)));
 return [...new Set(B[0].map(v=>v[0]))];
 }
 B=B.slice(0,-1).map((X,i)=>[...new Map(X.flatMap(a=>B[i+1].filter(b=>a.slice(1).join()===b.slice(0,-1).join()).map(b=>[Math.abs(a[0]-a[1]),Math.abs(a[1]-a[2]),Math.abs(a[2]-b[2])])).map(v=>[v.join(),v])).values()]);
 }throw Error("bad width");
}

function find(N,D){
const a=new Uint8Array(N),p=[];for(let i=2;i<N;i++)if(!a[i]){if(i>=3)p.push(i); if(i*i<N)for(let j=i*i;j<N;j+=i)a[j]=1;}
const z=p.slice(1).map((x,i)=>(x-p[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function scr(i,t){let g=0,min=Infinity,max=0,bit=0;for(let j=0;j<=t;j++){const x=z[i+j];min=Math.min(min,x);max=Math.max(max,x);g=gcd(g,x-z[i]);if((t&j)===j)bit^=x;}if(!g)return [0];let first=(bit&(g&-g))?g:0,A=[];for(let x=first;x<=max-min;x+=2*g)A.push(x);return A;}
const S=Array.from({length:D+1},(_,t)=>Array.from({length:z.length-t},(_,i)=>scr(i,t)));
function ribbons(R){
 if(R[0].length===1)return R[0][0];
 let B=R[0].slice(0,-1).map((x,i)=>x.flatMap(a=>R[0][i+1].map(b=>4*a+b)));
 const U=x=>x>>2,V=x=>x&3;
 for(let t=1;t<R.length;t++){
 const F=R[t];B=B.map((A,i)=>A.filter(q=>F[i].includes(Math.abs(U(q)-V(q)))));
 for(let i=1;i<B.length;i++){const r=new Set(B[i-1].map(V));B[i]=B[i].filter(q=>r.has(U(q)));}
 for(let i=B.length-2;i>=0;i--){const r=new Set(B[i+1].map(U));B[i]=B[i].filter(q=>r.has(V(q)));}
 if(F.length===1)return [...new Set(B[0].map(x=>Math.abs(U(x)-V(x))))];
 B=B.slice(0,-1).map((A,i)=>[...new Set(A.flatMap(a=>B[i+1].filter(b=>V(a)===U(b)).map(b=>4*Math.abs(U(a)-V(a))+Math.abs(U(b)-V(b)))))]);
 }}
function exact(R){
let W=[[]];for(const A of R[0])W=W.flatMap(r=>A.map(x=>r.concat(x)));
const possible=new Set();
for(let w of W){let ok=true;for(let j=1;j<R.length;j++){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));if(w.some((v,i)=>!R[j][i].includes(v))){ok=false;break;}}if(ok)possible.add(w[0]);}
return [...possible];}
let seen=0,strict=0,hot=0,examples=[],checked=0,H={},overTriple=0,overTripleHot=0;
for(let width=3;width<=13;width++)for(let t=2;t+width-1<=D;t++)for(let i=0;i+width<=S[t].length;i++){
 const A=S[t].slice(i,i+width);if(A.some(x=>x.at(-1)>3)||A.filter(x=>x.length>1).length<2)continue;
 let R=Array.from({length:width},(_,j)=>S[t+j].slice(i,i+width-j));let B=ribbons(R),E=exact(R);const w=solveCover(R);
if(w.a!==null){if(w.a.join()!=E.sort((a,b)=>a-b).join())throw [w,E,R];checked++;}
H[w.cover]=(H[w.cover]??0)+1;seen++;
const T=triple(R);if(T.some(x=>!B.includes(x))||E.some(x=>!T.includes(x)))throw [t,i,width,T,B,E];
if(T.length>E.length)overTriple++;
if(Math.max(...T)>1&&Math.max(...E)<=1)overTripleHot++;
 if(!E.length||E.some(e=>!B.includes(e)))throw [i,t,width];
 if(E.length<B.length){strict++;if(examples.length<8)examples.push({t,i,width,p:p.slice(i,i+t+width+1),R,B,E});
 if(Math.max(...B)>1&&Math.max(...E)<=1)hot++;}
}
return {N,D,seen,strict,hot,checked,H,overTriple,overTripleHot,examples};
}

const r=find(5000,18);
require("node:assert/strict").deepEqual([r.seen,r.checked,r.hot,r.overTripleHot,r.H[0]],[2749,2538,53,27,1123]);
console.log(JSON.stringify(r));
