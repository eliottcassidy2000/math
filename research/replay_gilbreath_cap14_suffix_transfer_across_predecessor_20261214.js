// Exact suffix hazard transfer from the cap-14 finite shape bank.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}



function haz(S,n,k,d,j){
 const G=S[n].map(w=>w.slice(1).map((x,i)=>(x-w[i])/2));
 let T=G.map(g=>g.map(x=>x&1));for(let l=0;l<d;l++)T=T.map(r=>r.slice(1).map((x,i)=>x^r[i]));
 const R=G.map(g=>{let H=g.slice(0,-1),edge=[],D=H.slice();while(D.length){edge.push(D.at(-1));D=D.slice(1).map((x,i)=>Math.abs(x-D[i]));}while(edge.length&&edge.at(-1)<2)edge.pop();let r=edge.reduce((r,x)=>Math.max(x,r-x),0),f=x=>edge.reduce((r,b)=>Math.abs(r-b),x),p=f(g.at(-1)),M=0;for(let a=1;a<g.at(-1);a++)if(r&&p<r&&f(a)>=r)M|=1<<a;return [+(r>0&&p>=r),M,p,r];});
 const F=new Map;T.forEach((r,i)=>{let z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
 const pairs=[...F.values()].flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).map(b=>[a,b])));
 return {G,T,R,pairs};
}

const S=shapes(), out={};
function advance(Q,b){return [Math.max(b,Q[0]-b),...Q.slice(1).map(x=>Math.abs(x-b))];}
function init(g){let H=g.slice(0,-1),V=[0,...Array.from({length:g.at(-1)},(_,i)=>i+1)],W=V;
 while(H.length){
  const q=H.at(-1);V=advance(V,q);if(q>=2)W=V;
  H=H.slice(1).map((x,i)=>Math.abs(x-H[i]));
 }return {g:g.at(-1),V,W};
}
function read(z){
 const {g,W}=z, R=W[0], p=W[g], b=+(R>0&&p>=R), M=R&&!b?W.slice(1,g).reduce((m,x,i)=>m|((x>=R)<<(i+1)),0):0;
 return [b,M];
}
function step(z,b){const V=advance(z.V,b);return {g:z.g,V,W:b>=2?V:z.W};}
function first(A,B,part,M){
 const Q=[[A,B,[]]], seen=new Set;
 for(let i=0;i<Q.length;i++){
  const [a,b,w]=Q[i], x=read(a),y=read(b);
  if(part<2?x[part]!==y[part]:x.join()!==y.join())return w;
  const q=[a.V,a.W,b.V,b.W].join('|');if(seen.has(q))continue;seen.add(q);
  for(let s=0;s<=M;s++)Q.push([step(a,s),step(b,s),[...w,s]]);
 }
 return null;
}

const pass=(g,y)=>{const a=[0,2*y];for(const x of g)a.push(a.at(-1)+2*x);
 return P.filter(p=>p<=a.length).every(p=>new Set(a.map(x=>x%p)).size<p);};

const C={};
for(const [n,k,d,j] of [[56,11,43,0],[57,10,44,1],[58,7,44,3]]){
 const {G,R,pairs}=haz(S,n,k,d,j), Z=G.map(init);
 for(let i=0;i<Z.length;i++)if(read(Z[i]).join()!==R[i].slice(0,2).join())throw Error('wrong initial diagnostic');
 const L=G.map(g=>{let a=g.slice(0,-1),buf=[];while(a.length){buf.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return buf;});
 const old=[0,0], unrestricted=[0,0], joint=[0,0], cappedJoint=[0,0], addedJoint=[0,0], ctx=[{},{},{}], F=[]; let jointMode=0;
 const sum=u=>u.reduce((c,d)=>c+d,0);
 for(const [a,b] of pairs){
  const U=L[a],V=L[b], B=7+Math.max(sum(U),sum(V));
  const W=[null,null],J=[null,null],K=[null,null];
  for(let m=0;m<2;m++)old[m]+=R[a][m]!==R[b][m];
  for(let m=0;m<3;m++){const w=first(Z[a],Z[b],m,7);const k=w?.length??"same";ctx[m][k]=(ctx[m][k]??0)+1;}
  for(let y=1;y<=B;y++){
   const va=U.reduce((x,q)=>Math.abs(x-q),y),vb=V.reduce((x,q)=>Math.abs(x-q),y);
   const X=read(step(Z[a],va)),Y=read(step(Z[b],vb)),ok=pass(G[a],y)&&pass(G[b],y);
   if(y<=7&&ok&&Math.abs(2*(G[a][0]-y))%3===2&&Math.abs(2*(G[b][0]-y))%3===2)jointMode++;
   for(let m=0;m<2;m++)if(X[m]!==Y[m]){
    const q={y,va,vb,X,Y};W[m]??=q;
    if(ok){J[m]??=q;if(y<=7)K[m]??=q;}
    // Any saturated disagreement is attained by arbitrarily large jointly admissible y;
    // null is retained as the finite-y replay's witness marker if not yet seen.
    if(y===B&&!J[m])J[m]={asymptotic:true,...q};
   }
  }
  for(let m=0;m<2;m++){unrestricted[m]+=!!W[m];joint[m]+=!!J[m];cappedJoint[m]+=!!K[m];addedJoint[m]+=!!J[m]&&R[a][m]===R[b][m];}
  F.push({a,b,J,K});
 }
 C[n]={count:pairs.length,old,unrestricted,joint,cappedJoint,addedJoint,ctx,jointMode};
 if(n===58){
  const f=F.find(w=>w.a===26&&w.b===68), y=12;
  if(!f.K[0] && f.J[1]?.y===y && pass(G[26],y)&&pass(G[68],y)){
   C[n].fixture={f,G:[G[26].join(''),G[68].join('')],binary:haz(S,n,k,d,j).T[26].slice(j,j+k).join('')};
  }else throw Error('58-mask fixture');
 }
}
const E={56:[65,39,5,60,22],57:[24,12,1,20,4],58:[20,6,0,19,1]};
for(const [n,c] of Object.entries(C))if(JSON.stringify([c.count,...c.old,...c.unrestricted])!==JSON.stringify(E[n]))throw Error('one-predecessor counts');
if(C[58].ctx[1][1]!==1||C[58].ctx[1][2]!==10||C[58].ctx[1].same!==9||C[58].joint[1]!==1)throw Error('continuation counts');
if(C[58].jointMode!==0)throw Error("half-gap preserving both cap and mode");
console.log(C);
