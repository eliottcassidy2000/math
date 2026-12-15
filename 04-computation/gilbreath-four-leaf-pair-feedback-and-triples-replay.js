const N=15000,D=20,B=64;
const sieve=new Uint8Array(N),p=[];
for(let j=2;j<N;j++)if(!sieve[j]){if(j>2)p.push(j);for(let k=j*j;k<N;k+=j)sieve[k]=1;}
const g=p.slice(1).map((x,i)=>(x-p[i])/2),abs=Math.abs,G=(a,b)=>b?G(b,a%b):abs(a);
if(Math.max(...g)>=B)throw Error("packing width");
function domain(i,d){
 let k=0,lo=g[i],hi=lo,m=0;
 for(let j=0;j<=d;j++){let x=g[i+j];k=G(k,x-g[i]);lo=Math.min(lo,x);hi=Math.max(hi,x);if(!(j&~d))m^=x;}
 if(!k)return new Set([0]);let S=new Set();
 for(let x=m&(k&-k)?k:0;x<=hi-lo;x+=2*k)S.add(x);return S;
}
function init(U,w){return Array.from({length:U.length-w+1},(_,i)=>{let S=[0];for(let j=0;j<w;j++)S=S.flatMap(q=>[...U[i+j]].map(x=>q+x*B**j));return new Set(S);});}
function advance(R,w,S){
 const f=B**(w-1);
 return R.slice(1).map((T,i)=>{const groups=new Map,O=new Set;
  for(let y of T){const k=y%f,l=groups.get(k)??[];l.push(y);groups.set(k,l);}
  for(let x of R[i])for(let y of groups.get(Math.floor(x/B))??[]){
   let t=x,u=y,last=0,good=true,code=0;
   for(let j=0;j<w;j++){let a=t%B,b=u%B,v=abs(a-b);if(!S[i+j].has(v)){good=false;break;}code+=v*B**j;t=Math.floor(t/B);u=Math.floor(u/B);}
   if(good)O.add(code);
  }return O;
 });
}
function marginals(R,w,n) {
 const M=Array(n).fill(null);
 for(let i=0;i<R.length;i++){const Q=Array.from({length:w},()=>new Set());
  for(let z of R[i])for(let j=0;j<w;j++){Q[j].add(z%B);z=Math.floor(z/B);}
  for(let j=0;j<w;j++)M[i+j]=M[i+j]===null?Q[j]:new Set([...M[i+j]].filter(x=>Q[j].has(x)));
 }
 return M;
}
function box(U,S,d){
 const k=Math.min(3,d-2);
 return S.map((T,i)=>{
  const V=new Set(),v=[];
  function run(j){
   if(j<=k){for(let x of U[d-k][i+j]){v[j]=x;run(j+1);}return;}
   let q=v.slice(0,k+1);
   for(let t=1;t<=k;t++){
    q=q.slice(1).map((x,l)=>abs(x-q[l]));
    const row=t===k?S:U[d-k+t];
    if(q.some((x,l)=>!row[i+l].has(x)))return;
   }V.add(q[0]);
  }run(0);return V;
 });
}
const report={cells:0,finalJoinWin:0,finalJoinBinary:0,feedbackWin:0,feedbackBinary:0,triplesOverStatic:0,triplesOverFeedback:0,feedbackOverTriples:0,triplesNewBinary:0};
const F=[],V=[];let P,R,H;let actual=g;let first,beat,ex;
for(let d=1;d<=D;d++){
 actual=actual.slice(1).map((x,i)=>abs(x-actual[i]));if(d<2)continue;
 const S=actual.map((_,i)=>domain(i,d));
 if(d===2){F[d]=V[d]=S;P=H=init(S,2);R=init(S,3);continue;}
 P=advance(P,2,S);R=advance(R,3,S);H=advance(H,2,S);
 const pm=marginals(P,2,S.length),rm=marginals(R,3,S.length);
 V[d]=box(V,S,d);const U=box(F,S,d);
 H=H.map((X,i)=>new Set([...X].filter(z=>U[i].has(z%B)&&U[i+1].has(Math.floor(z/B)))));
 F[d]=marginals(H,2,S.length);
 for(let i=0;i<S.length;i++){
  const C=new Set([...pm[i]].filter(x=>V[d][i].has(x))),T=F[d][i],L=rm[i];
  if(![C,T,L].every(x=>x.has(actual[i]))||[...T].some(x=>!C.has(x)))throw Error("truth or containment");
  const cap=Math.max(...C),tar=Math.max(...T),trip=Math.max(...L);
  const a=Math.max(...pm[i]),b=Math.max(...V[d][i]);report.cells++;
  if(cap<Math.min(a,b))report.finalJoinWin++;
  if(cap<=1&&Math.min(a,b)>1)report.finalJoinBinary++;
  if(tar<cap){report.feedbackWin++;first??=[d,p.slice(i,i+d+2),[...C],[...T],actual[i]];}
  if(tar<=1&&cap>1){report.feedbackBinary++;beat??=[d,p.slice(i,i+d+2),[...C],[...T],actual[i]];}
  if(trip<cap)report.triplesOverStatic++;
  if(trip<tar)report.triplesOverFeedback++;
  if(tar<trip)report.feedbackOverTriples++;
  if(trip<=1&&cap>1){report.triplesNewBinary++;ex??=[d,p.slice(i,i+d+2),[...C],[...L],actual[i]];}
 }
}
console.log(JSON.stringify({report,first,beat,ex},null,2));