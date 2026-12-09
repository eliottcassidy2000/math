// node replay.mjs
const ck=(a,s)=>{if(!a)throw Error(s);},mod=(a,m)=>(a%m+m)%m;
function wedge(x,y,Q){
 const f=t=>Math.min(t,Q-1-t),a=f(x),b=f(y);
 return Math.min(a,b)+","+Math.max(a,b);
}
for(const Q of [8,16,32,64,128]){
 const M=Q*Q,O=[],Ws=[];
 for(let i=0,w=0;i<M;i++,w=mod(9*w-21,M)){O.push(w);Ws.push(wedge(w%Q,w>>Math.log2(Q),Q));}
 ck(new Set(O).size===M,"one phase cycle");
 const quarter=M/4,polls=new Map();
 for(let i=0;i<M;i++){
  const w=O[i],j=(i+quarter)%M,k=Ws[i]+"|"+Ws[j],y=Math.floor(w/Q);
  ck(O[j]===mod(w-quarter,M),"backward quarter");
  if(polls.has(k))ck(polls.get(k)===y,"two-poll high digit");
  polls.set(k,y);
 }
 if(Q>=32)ck(new Set(Ws.map((s,i)=>s+"|"+Ws[(i+M/16)%M])).size===M,"sixteenth full recovery");
 if(Q===8){
  const distinct=(...ss)=>new Set(O.map((_,i)=>ss.map(s=>Ws[(i+s)%M]).join("|"))).size;
  ck(Math.max(...O.slice(1).map((_,j)=>distinct(0,j+1)))===53,"two-poll optimum");
  ck(distinct(0,5,16)===64,"three poll recovery");
 }
}
const n=5,E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
function *perm(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const q of perm(a.filter((_,j)=>j!==i)))yield[a[i],...q];}
const Ps=[...perm([0,1,2,3,4])],J={},L=new Set();
const rev=m=>[5,4,2,3,1,0].reduce((z,x,i)=>z|((m>>x&1)<<i),0);
for(let m=0;m<64;m++){
 const a=(i,j)=>i<j?(j===i+1?1:(m>>E.findIndex(([x,y])=>x===i&&y===j)&1)):1-a(j,i);
 let c=1<<20;
 for(const p of Ps){let z=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z|=a(p[i],p[j])<<k++;
  c=Math.min(c,z,z^1023);}
 J[c]=(J[c]||0)+1;L.add(Math.min(m,m^63,rev(m),rev(m)^63));
}
ck(L.size===20&&Object.values(J).sort((a,b)=>a-b).join()==="1,1,2,3,5,9,9,10,11,13","quotient counts");
function rank(A,p){let k=0;for(let j=0;j<A[0].length;j++){
 const s=A.findIndex((u,i)=>i>=k&&mod(u[j],p));if(s<0)continue;
 [A[k],A[s]]=[A[s],A[k]];
 let a=1;while(mod(a*A[k][j],p)!==1)a++;
 for(let t=k+1;t<A.length;t++){const b=mod(A[t][j]*a,p);for(let i=j;i<A[0].length;i++)A[t][i]=mod(A[t][i]-b*A[k][i],p);}
 k++;}return k;}
for(let Q=4;Q<=16;Q+=2){
 const D=new Map();for(let i=0;i<Q;i++)for(let j=0;j<Q;j++){
  const key=wedge(i,j,Q),row=D.get(key)||Array(6*Q-2).fill(0);
  for(const c of [i,Q+j,2*Q+i+j,4*Q-1+i-j+Q-1])row[c]++;
  D.set(key,row);
 }
 ck(rank([...D.values()].map(x=>x.slice()),101)===3*Q/2-3,"odd-field wedge rank");
 ck(rank([...D.values()].map(x=>x.slice()),2)===Q/2,"binary wedge rank");
}
const zero=(x,M)=>mod(x,M)<M/2;
for(const M of [16,64,256])for(let j=-25;j<=25;j++)for(let u=0;u<M/2;u++){
 const D=j*M+u;
 for(let e=1-M/4;e<M/4;e++){
  if(zero(D+e,M))ck(Math.floor((D+e)/M)===j,"no flat wrap");
  if(zero(D+e,4*M))ck(Math.floor((D+e)/(4*M))===Math.floor(j/4)&&mod(j,4)!==3,"contraction at radix-four jump");
 }
}
console.log("tiling and wedge quotients, timed bit recovery, tomography and band unwrapping verified");
