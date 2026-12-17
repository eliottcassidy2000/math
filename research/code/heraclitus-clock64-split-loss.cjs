// node heraclitus-clock64-split-loss.cjs
for(const p of [193,257]){
 const mod=x=>(x%p+p)%p,pow=(x,n)=>{let y=1;while(n--)y=y*x%p;return y};
 const roots=Array.from({length:p-1},(_,i)=>i+1).filter(x=>pow(x,32)===p-1);
 if(roots.length!==32)throw Error("roots");
 const perm=Array.from({length:32},(_,j)=>roots.map(x=>roots.indexOf(pow(x,2*j+1))));
 const table=roots.map(x=>Array.from({length:32},(_,j)=>pow(x,j)));
 function bank(v,start,sg){
  const a=new Uint16Array(65536);a[0]=mod(-sg*v.slice(start,start+16).reduce((a,b)=>a+b,0));
  for(let j=1;j<65536;j++){let b=j&-j,k=31-Math.clz32(b);a[j]=mod(a[j-b]+2*sg*v[start+k]);}
  return a;
 }
 const B=table.map(v=>[bank(v,0,1),bank(v,16,-1)]);
 const orbit=q=>new Set(perm.map(v=>q.map(j=>v[j]).sort((a,b)=>a-b).reduce((s,x)=>32*s+x,0)));
 const must=(o,key)=>![...o].some(x=>x<key);
 const signed=(w,u)=>{let z=0;for(let j=0;j<32;j++){let e=(u*j)&63;if(((w>>>j)&1)^(e>>>5))z|=1<<(e&31);}return z>>>0;};
 const M=[0,0,0],W=[,,, ,new Set(),new Set()];
 const counts=[0,0,0];
 for(let i=0;i<32;i++){
  const o=orbit([i]);if(!must(o,i))continue;counts[0]++;
  const [A,D]=B[i],h=new Uint32Array(p);
  for(let a=0;a<65536;a++)h[A[a]]++;
  for(let b=0;b<65536;b++)M[0]+=o.size*h[D[b]];
 }
 for(let i=0;i<32;i++)for(let j=i+1;j<32;j++){
  const o=orbit([i,j]);if(!must(o,32*i+j))continue;counts[1]++;
  const [A,D]=B[i],[C,F]=B[j],h=new Uint32Array(p*p);
  for(let a=0;a<65536;a++)h[A[a]+p*C[a]]++;
  for(let b=0;b<65536;b++)M[1]+=o.size*h[D[b]+p*F[b]];
 }
 for(let i=0;i<32;i++)for(let j=i+1;j<32;j++)for(let k=j+1;k<32;k++){
  const o=orbit([i,j,k]);if(!must(o,1024*i+32*j+k))continue;counts[2]++;
  const [A,D]=B[i],[C,F]=B[j],[E,G]=B[k],m=new Map(),next=new Uint32Array(65536);
  for(let a=1;a<65536;a+=2){let x=A[a]+p*C[a]+p*p*E[a];next[a]=m.get(x)||0;m.set(x,a);}
  for(let b=0;b<65536;b++)for(let a=m.get(D[b]+p*F[b]+p*p*G[b])||0;a;a=next[a]){
   M[2]+=2*o.size;let n=0;for(const [U,V] of B)n+=U[a]===V[b];
   if(n>5)throw Error("more than five losses");
   if(n>=4)for(let u=1;u<64;u+=2){const z=signed((a|b<<16)>>>0,u);W[n].add(z).add((~z)>>>0);}
  }
 }
 const H=Array(6).fill(0);H[5]=W[5].size;H[4]=W[4].size;
 H[3]=M[2]-4*H[4]-10*H[5];H[2]=M[1]-3*H[3]-6*H[4]-10*H[5];
 H[1]=M[0]-2*H[2]-3*H[3]-4*H[4]-5*H[5];H[0]=2**32-H.slice(1).reduce((a,b)=>a+b,0);
 const max=H[5]?5:4,sets=new Map(),hist={};
 for(const w of W[max]){
  const a=w&65535,b=w>>>16,lost=roots.filter((_,i)=>B[i][0][a]===B[i][1][b]);
  if(lost.length!==max)throw Error("orbit");
  const key=lost.join(",");sets.set(key,(sets.get(key)||0)+1);
 }
 for(const n of sets.values())hist[n]=(hist[n]||0)+1;
 const expect=p===193?[3636895744,606685184,48831488,2455552,97280,2048]:[3791309824,473749504,28730368,1138688,38912,0];
 if(H.join()!==expect.join())throw Error("count");
 console.log({p,counts,M,H,namedSets:sets.size,hist});
}
