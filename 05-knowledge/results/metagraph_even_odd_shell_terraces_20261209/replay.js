
function env(n){
 const m=[],ids=new Map();for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){ids.set(i*n+j,m.length);m.push([i,j])}
 const mir=m.map(([i,j])=>ids.get((n-1-j)*n+(n-1-i)));
 return {m,mir,full:(1<<m.length)-1};
}
function bits(n,ts,E=env(n)){
 const a=Array(n).fill(0);for(let i=0;i<n-1;i++)a[i]|=1<<(i+1);
 for(let k=0;k<E.m.length;k++){const [i,j]=E.m[k];if(ts>>k&1)a[i]|=1<<j;else a[j]|=1<<i}
 return a
}
function hw(a){let d=0;for(;a;a&=a-1)d++;return d}
function c3(A){const n=A.length;let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){const z=(A[i]>>j&1)+(A[j]>>k&1)+(A[k]>>i&1);if(z===3||z===0)t++}return t}
function eq(A,B){
 const n=A.length,sa=A.map(hw),sb=B.map(hw),q=Array(n).fill(-1),U=A.map((_,i)=>A.map((_,j)=>j).filter(j=>sa[i]===sb[j]));
 const ord=U.map((_,i)=>i).sort((i,j)=>U[i].length-U[j].length);
 function rec(i,mask){
  if(i===n)return true;
  const v=ord[i];
  for(const w of U[v])if(!(mask>>w&1)){
   let good=true;for(let j=0;j<i;j++){const x=ord[j];if((A[v]>>x&1)!==(B[w]>>q[x]&1)){good=false;break}}
   if(good){q[v]=w;if(rec(i+1,mask|1<<w))return true}
  }
  return false
 }
 return rec(0,0)
}
function masks(n,E=env(n)){return E.mir.flatMap((j,i)=>j<i?[]:[(1<<i)|(1<<j)])}
function even(n){const E=env(n),mm=masks(n,E);let zero=0,loops=0,cross=0,example=null;
 for(let h=0;h<1<<mm.length;h++){let T=0;for(let i=0;i<mm.length;i++)if(h>>i&1)T|=mm[i];if(T>(T^E.full))continue;
  const A=bits(n,T,E),B=bits(n,T^E.full,E);
  const delta=hw(A[0])-hw(A[n-1])-1;
  if(delta!==c3(B)-c3(A))throw Error("triangle");
  if(delta!==0)continue;
  zero++;
  if(eq(A,B)){loops++}else{cross++;if(!example)example={A,B,t:c3(A),degrees:A.map(hw)}}
 }
 return {n,zero,loops,cross,example}
}


function neutralLoops(n){
 const k=n>>1, pos=[],ii=Array.from({length:n},()=>Array(n).fill(-1)),base=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(ii[i][j]<0){let h=base.length;base.push([i,j]);ii[i][j]=ii[n-1-j][n-1-i]=h}
  pos.push([i,j,ii[i][j]])
 }
 const N=base.length,sp=[...new Set(pos.filter(([i,j])=>j-i===1).map(x=>x[2]))];
 let sigma=new Int32Array(n), perm=[], seen=new Map(), workers=0, odd=0, maxfree=0,cyc={};
 const P=new Int32Array(N+1),F=new Int8Array(N+1);
 function find(x){if(P[x]===x)return x;const p=P[x];P[x]=find(p);F[x]^=F[p];return P[x]}
 function join(x,y,w){let a=find(x),b=find(y);let e=w^F[x]^F[y];if(a===b)return e===0;P[a]=b;F[a]=e;return true}
 function act(z){
  for(let i=0;i<k;i++){sigma[i]=z>>i&1?n-1-perm[i]:perm[i];sigma[n-1-i]=n-1-sigma[i]}
  for(let i=0;i<=N;i++){P[i]=i;F[i]=0} for(const p of sp)join(p,N,1);
  for(const [i,j,r] of pos){const u=sigma[i],v=sigma[j],a=Math.min(u,v),b=Math.max(u,v);if(!join(r,ii[a][b],Number(u>v)^Number(b-a===1)))return}
  workers++; let list=[], vv=0; for(let i=0;i<k;i++)if(!(vv>>i&1)){let j=i,odd=0,len=0;do{vv|=1<<j;len++;odd^=z>>j&1;j=perm[j]}while(j!==i);list.push((odd?'-':'+')+len)} const K=list.sort().join(',');cyc[K]=(cyc[K]||0)+1;
  const fixed=find(N),f=F[N],roots=new Map(),root=[],off=[];
  for(let x=0;x<N;x++){const p=find(x);if(p!==fixed&&!roots.has(p))roots.set(p,roots.size);root[x]=p===fixed?-1:roots.get(p);off[x]=F[x]^(p===fixed?f:0)}
  maxfree=Math.max(maxfree,roots.size);
  for(let h=0;h<2**roots.size;h++){let x=0n;for(let r=0;r<N;r++)if(off[r]^(root[r]>=0?(h>>root[r]&1):0))x|=1n<<BigInt(r);seen.set(x,(seen.get(x)||0)+1)}
 }
 function walk(i,t){if(i===k){for(let z=1;z<1<<k;z++)if(hw(z)%2)act(z);return}
  for(let p=0;p<k;p++)if(!(t>>p&1)){perm[i]=p;walk(i+1,t|1<<p)}
 }
 walk(0,0);
 const distribution={};for(const a of seen.values())distribution[a]=(distribution[a]||0)+1;
 return {n,loopWords:seen.size,loops:seen.size/2,permutations:workers,maxfree,distribution,cyc}
}


function graceful(k,emit){
 let t=0;const addr=Array(k).fill(0),all=(1<<(k-1))-1;
 function dfs(j,path,used,last){
  if(j===k){t++;if(emit)emit(addr);return}
  for(let u=all^used;u;u&=u-1){
   let b=u&-u,d=32-Math.clz32(b);
   for(let s of [d,-d]){
    const z=(last+s+2*k)%(2*k),f=1<<(z%k);
    if(path&f)continue;
    addr[j]=z;dfs(j+1,path|f,used|b,z)
   }
  }
 }
 dfs(1,1,0,0);return t
}


function graceWord(z){
 const k=z.length,n=2*k,x=z.concat(z.map(v=>(v+k)%n).reverse());
 const at=new Int32Array(k+1),bit=new Int8Array(k+1);
 for(let i=0;i<k;i++){
  const e=(x[i+1]-x[i]+n)%n,d=Math.min(e,n-e);
  at[d]=e===d?x[i]:x[i+1];bit[d]=+(e===d)
 }
 let w="";
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){
  const e=(x[j]-x[i]+n)%n,d=Math.min(e,n-e),u=e===d?x[i]:x[j];
  w+=(bit[d]^+((u-at[d]+n)%n>=k)^+(e!==d))
 }
 return w
}
function cgram(k){
 const S=new Set();let dup=0;const n=graceful(k,a=>{const w=graceWord(a);if(S.has(w))dup++;else S.add(w)});
 return {k,words:n,distinct:S.size,loops:S.size/2,dup}
}

function must(p,msg){if(!p)throw Error(msg)}
function choose(n,k){if(k<0||k>n||!Number.isInteger(k))return 0; let q=1;for(let i=1;i<=k;i++)q=q*(n+1-i)/i;return q}
function shellReplay(n){
 const E=env(n),V=new Map(),spine=(i,j)=>+(j===i+1),val=(A,i,j)=>A[i]>>j&1;
 for(let t=0;t<=E.full;t++){
  const A=bits(n,t,E),B=bits(n,t^E.full,E);let key=[],mass=1;
  for(let lo=0,hi=n-1,j=n;j>=3;j-=2,lo++,hi--){
   const Am=[],Bm=[];
   for(let i=lo;i<=hi;i++){
    Am.push((A[i]>>lo)&((1<<j)-1));
    Bm.push((B[i]>>lo)&((1<<j)-1))
   }
   const d=c3(Bm)-c3(Am);let v=0;
   for(let i=lo+2;i<hi;i++)v+=val(A,lo,i)!==val(A,lo+hi-i,hi);
   must(d===hw(Am[0])-hw(Am[j-1])-1,"endpoint reading");
   must(((d+j-v)&1)===0,"shell parity");
   mass*=choose(j-3,v)*2**v*choose(j-2-v,(j-2-v+d)/2);
   key.push([d,v])
  }
  const K=JSON.stringify(key), old=V.get(K)??[0,mass];old[0]++;V.set(K,old);
 }
 for(const [a,b] of V.values())must(a===b,"factorized bucket mass");
 return V.size
}
const shell=[];for(let n=3;n<=7;n++)shell.push([n,shellReplay(n)]);
const loops=[1,2,4,24,88,288,1856,11232,97088], answer=[];
for(let k=2;k<=10;k++){
 const z=cgram(k);
 must(z.loops===loops[k-2]&&z.dup===0,"terrace recovery");
 if(k<=7){const q=neutralLoops(2*k);must(q.loops===z.loops,"centralizer constraints");must(Object.keys(q.cyc).join("")==="-"+k,"full-cycle necessity")}
 if(k<=4)must(even(2*k).loops===z.loops,"direct isomorphism");
 answer.push(z)
}
console.log(JSON.stringify({shell,answer}));
