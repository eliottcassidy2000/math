function solve(d,s,k,W,forbidden,root){
 const n=d.length,mod=x=>((x%W)+W)%W, up=(x,r)=>x+mod(r-x), dn=(x,r)=>x-mod(x-r);
 const h=[0];for(const v of d)h.push(h.at(-1)+2*v);
 const ok=(j,z)=>forbidden.every(([p,m])=>(h[j]+2*z)%p!==m);
 const table=new Map;
 function go(v,z){
  const key=JSON.stringify(v)+":"+z;
  if(table.has(key))return table.get(key);
  const [a,b,T,A,B,ch]=v,kids=new Map(ch.map(c=>[c[0],c]));
  let M=new Map([["0,0,0,0,0,0",[0,0,0,0,0,0]]]),fixed=0;
  for(let j=a;j<b;){
   const c=kids.get(j),Q=new Map;
   for(const f of M.values()){
    const phase=mod(z+fixed+f[0]+f[2]);
    if(c){
     for(const [l,u] of go(c,phase)){
      const g=f.slice();g[4]+=l;g[5]+=u;Q.set(g.join(),g);
     }
    }else{
     for(let r=0;r<W;r++){
      const l=up(Math.max(-k,1-d[j]),r),u=dn(k,r);
      if(l>u||!ok(j+1,mod(phase+r)))continue;
      const g=f.slice(),i=s[j]?0:2;g[i]+=l;g[i+1]+=u;Q.set(g.join(),g);
     }
    }
   }
   M=Q;if(c){fixed+=c[2];j=c[1]}else j++;
  }
  const Z=new Map,D=T-fixed;
  if(ok(a,z)&&ok(b,mod(z+T)))for(const [p,P,q,Q,l,u] of M.values()){
   if(mod(p+q-D))continue;
   const x=Math.max(p,D-Q),y=Math.min(P,D-q);if(x>y)continue;
   const a=Math.max(l+x,up(A,l+x)),b=Math.min(u+y,dn(B,l+x));
   if(a<=b)Z.set([a,b].join(),[a,b]);
  }
  const out=[...Z.values()];table.set(key,out);return out;
 }
 return [...new Set(go(root,0).flatMap(([l,u])=>Array.from({length:1+(u-l)/W},(_,i)=>l+W*i)))].sort((a,b)=>a-b);
}
function brute(d,s,k,W,forbidden,root){
 const n=d.length,mod=x=>((x%W)+W)%W;
 const h=[0];for(const v of d)h.push(h.at(-1)+2*v);
 const ok=(j,z)=>forbidden.every(([p,m])=>(h[j]+2*mod(z))%p!==m);
 const x=[],out=new Set;
 function sum(v){
  const [a,b,T,A,B,ch]=v;let r=0,z=0;
  for(let j=a;j<b;j++){z+=x[j];if(s[j])r+=x[j]}
  if(z!==T||r<A||r>B||ch.some(c=>sum(c)===null))return null;
  return r;
 }
 function go(j,z){
  if(!ok(j,z))return;
  if(j===n){const r=sum(root);if(r!==null)out.add(r);return;}
  for(let e=Math.max(-k,1-d[j]);e<=k;e++){x[j]=e;go(j+1,z+e);}
 }
 go(0,0);return [...out].sort((a,b)=>a-b);
}
let seed=8831;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let nonempty=0;
for(let i=0;i<1536;i++){
 const n=4+rand(4),k=1+rand(3),W=[3,5,7,15][rand(4)],d=Array.from({length:n},()=>1+rand(8)),s=d.map(()=>rand(2)),f=(W===15?[3,5]:[W]).map(p=>[p,1+rand(p-1)]);
 const a=rand(2),b=n-rand(2),m=(a+b)>>1;
 const x=d.map(v=>Math.max(1-v,rand(2*k+1)-k));
 const mark=(a,b,ch)=>{let T=0,p=0;for(let j=a;j<b;j++){T+=x[j];if(s[j])p+=x[j]}return [a,b,T+(rand(7)===0?1:0),p-rand(4),p+rand(4),ch]};
 const ch=i%3===0?[mark(a,a+1,[]),mark(a+1,b,[])]:[mark(a,b,[mark(m,m+1,[])])];
 const root=mark(0,n,ch);
 const u=solve(d,s,k,W,f,root),v=brute(d,s,k,W,f,root);
 if(u.length)nonempty++;
 if(String(u)!==String(v))throw Error(JSON.stringify({d,s,k,W,f,root,u,v}));
}
console.log({tests:1536,nonempty});

function inverse(d,s,W,f,root){
 const E=(d.length+function count(v){return 1+v[5].reduce((a,c)=>a+count(c),0)}(root))*(W-1);
 const j=1+Math.ceil(2*E/W),starts=[...new Set([0,...d.map(x=>Math.max(0,Math.ceil((x-W)/W)))])].sort((a,b)=>a-b);
 function merge(A,B,op,add){
  const C=new Map,put=(m,c)=>C.set(m,C.has(m)?op(C.get(m),c):c);
  if(add)for(const [a,b] of A)for(const [c,d] of B)put(a+c,b+d);
  else for(const [a,b] of [...A,...B])put(a,b);
  return C;
 }
 const one=(a,b)=>new Map([[a,b]]),neg=A=>new Map([...A].map(([a,b])=>[-a,-b]));
 for(let i=0;i<starts.length;i++){
  const q0=starts[i],q1=starts[i+1]??Infinity,C=new Set([q0]);
  function check(L,U){for(const [a,b] of L)for(const [c,d] of U)if(c>a){
   const t=Math.ceil((b-d)/(c-a));for(let q=Math.max(q0,t-j);q<q1&&q<=t+j;q++)C.add(q);
  }}
  function go(v){
   const [a,b,T,A,B,ch]=v,K=new Map(ch.map(c=>[c[0],c])),S=[0,0,0,0,0,0];let L=one(0,0),U=one(0,0);
   for(let h=a;h<b;){
    const c=K.get(h);
    if(c){let [l,u]=go(c);L=merge(L,l,Math.max,true);U=merge(U,u,Math.min,true);S[4]+=c[2];h=c[1];}
    else{let t=s[h]?0:2,un=W*q0+W-1<d[h]-1;S[t]+=un?1-W:1-d[h];S[t+1]+=un?-W:0;S[5]+=s[h]?1:0;h++;}
   }
   const p=ch.reduce((n,c)=>n-(c[1]-c[0]),b-a),D=T-S[4],k=S[5];
   let l=merge(one(S[1],S[0]),one(-(p-k)*W,D-(W-1)*(p-k)),Math.max,false);
   let u=merge(one(k*W,k*(W-1)),one(-S[3],D-S[2]),Math.min,false);
   check(l,u);
   l=merge(merge(l,L,Math.max,true),one(0,A),Math.max,false);
   u=merge(merge(u,U,Math.min,true),one(0,B),Math.min,false);
   check(l,u);return [l,u];
  }
  go(root);
  for(const q of [...C].sort((a,b)=>a-b))if(solve(d,s,W*q+W-1,W,f,root).length)return q;
 }
 return Infinity;
}
let yes=0;
for(let i=0;i<384;i++){
 const n=4+rand(4),W=[3,5,7,15][rand(4)],d=Array.from({length:n},()=>1+rand(30)),s=d.map(()=>rand(2)),f=(W===15?[3,5]:[W]).map(p=>[p,1+rand(p-1)]);
 const a=rand(2),b=n-rand(2),m=(a+b)>>1,x=d.map(v=>Math.max(1-v,rand(49)-24));
 const mark=(a,b,ch)=>{let T=0,p=0;for(let j=a;j<b;j++){T+=x[j];if(s[j])p+=x[j]}return [a,b,T,p-rand(4),p+rand(4),ch]};
 const root=mark(0,n,i%3===0?[mark(a,a+1,[]),mark(a+1,b,[])]:[mark(a,b,[mark(m,m+1,[])])]);
 let ref=Infinity,H=root[2]+d.reduce((a,b)=>a+b,0)+Math.max(...d)+1;
 for(let q=0;q<=Math.ceil(H/W);q++)if(solve(d,s,W*q+W-1,W,f,root).length){ref=q;break;}
 const v=inverse(d,s,W,f,root);if(v!==ref)throw Error(JSON.stringify({d,s,W,f,root,v,ref}));if(v!==Infinity)yes++;
}
console.log({inverseChecks:384,finite:yes});
