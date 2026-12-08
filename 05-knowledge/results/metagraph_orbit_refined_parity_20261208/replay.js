"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(z,m)=>{if(!z)throw Error(m)};
const C=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r};
for(let n=3;n<=6;n++){
 const V=R(n),pairs=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j])),E=pairs.filter(([i,j])=>j-i>1),m=E.length;
 const sig=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const fix=R(m).filter(i=>sig[i]===i),rep=R(m).filter(i=>sig[i]>i),f=fix.length,r=rep.length,N=1<<m;
 const perm=[];function pr(w,S){if(!S.length){perm.push(w);return}for(const x of S)pr([...w,x],S.filter(y=>x!==y));}pr([],V);
 const refl=R(N).map(x=>R(m).reduce((a,i)=>a|((x>>i&1)<<sig[i]),0));
 function canon(t){
  const arc=V.map(()=>Array(n).fill(false));
  for(const [i,j] of pairs){const k=E.findIndex(([a,b])=>a===i&&b===j),b=k<0||Boolean(t>>k&1);arc[i][j]=b;arc[j][i]=!b;}
  let best=1<<pairs.length;
  for(const w of perm){let z=0,i=0;for(const [a,b] of pairs)z|=Number(arc[w[a]][w[b]])<<i++;if(z<best)best=z;}
  return best;
 }
 const cls=R(N).map(canon),id=cls.map((c,i)=>Math.min(c,cls[refl[i]])), nodes=new Map(),bij=new Map(),mirror=new Map(),K=[];
 for(const [t,u] of id.entries()){
  if(!nodes.has(u))nodes.set(u,[0,0]);const q=nodes.get(u);q[0]++;q[1]+=refl[t]===t;
 }
 const bucket=x=>[fix.reduce((a,i)=>a+(x>>i&1),0),rep.filter(i=>(x>>i&1)&&(x>>sig[i]&1)).length,rep.filter(i=>((x>>i)^(x>>sig[i]))&1).length];
 for(let a=0;a<=f;a++)for(let b=0;b<=r;b++)for(let c=0;c<=r-b;c++)if(a+b+c)K.push({a,b,c,name:[a,b,c].join(),deg:C(f,a)*C(r,b)*C(r-b,c)*2**c});
 const B=R(N).map(bucket),totals=new Map();
 function add(k,w){totals.set(k,(totals.get(k)||0)+w)}
 for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){
  const q=B[x^y].join(),u=id[x],v=id[y];
  add("T/"+q+"/"+u,1);add("T/"+q+"/"+v,1);
  if(refl[x]===x&&refl[y]===y){add("B/"+q+"/"+u,1);add("B/"+q+"/"+v,1);}
  else if(refl[x]===y){ck(u===v,"hidden loop");mirror.set(q,(mirror.get(q)||0)+1);}
  else {const k=[q,Math.min(u,v),Math.max(u,v)].join("/");bij.set(k,(bij.get(k)||0)+1);}
 }
 for(const w of bij.values())ck(w%2===0,"ordinary black twins");
 for(const {a,b,c,name,deg} of K){
  ck((mirror.get(name)||0)===(a===0&&c===0?2**(f+r-1)*C(r,b):0),"mirror count");
  for(const [u,[M,S]] of nodes){
   ck((totals.get("T/"+name+"/"+u)||0)===deg*M,"total degrees");
   ck((totals.get("B/"+name+"/"+u)||0)===(c===0?deg*S:0),"blue degrees");
   ck(S?M%2===1&&S%2===1:M%4===2,"fiber parity");
  }
 }
 const full=[f,r,0].join();ck(!mirror.get(full),"full flip has no mirror loops");
 console.log({n,m,f,r,mergedNodes:nodes.size,layers:K.length,ordinaryBlackPairs:bij.size,mirrorLayers:[...mirror]});
}
