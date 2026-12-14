// Exact reserved mixed cut, from Euler's typed-shadow replay.
// https://github.com/eliottcassidy2000/each-problem/commit/254cc1c03f0036cc20b0fd4af32e3114fe847390

function typed(n,u,E,L,cut=true){
 const pc=x=>x.toString(2).replaceAll('0','').length,C=x=>x*(x-1)/2,U=[0,0,1,2,4,5,7,9,12,14];
 const A=Array(n).fill(0);for(const [a,b] of E){A[a]|=1<<b;A[b]|=1<<a;}
 const total=L.reduce((s,x)=>s+x,0);let rows=[];
 for(let mask=0;mask<1<<n;mask++){
  const w=pc(mask),x=n-w;if(w>u||total<2*u-w)continue;
  const P=[],N=[];for(let i=0;i<n;i++)((mask>>i)&1?P:N).push(i);
  if(P.some(i=>L[i]===0))continue;
  const S=P.reduce((s,i)=>s+L[i]-1,0),X=N.reduce((s,i)=>s+L[i],0);
  const p=E.filter(([a,b])=>(mask>>a&1)&&(mask>>b&1)).length,b=E.filter(([a,b])=>(mask>>a&1)!==(mask>>b&1)).length,g=E.length-p-b;
  let V=w*x-b;
  if(cut){
   // Bipartite max-flow via all cuts. Given source-side simple subset B,
   // each nonsimple site is placed on its cheaper side.
   for(let a=mask;;a=(a-1)&mask){
     let cap=P.reduce((s,i)=>s+((a>>i&1)?0:L[i]-1),0);
     for(const j of N) cap+=Math.min(L[j],pc(a&~A[j]));
     V=Math.min(V,cap);if(!a)break;
   }
  }
  let Emax=-1;
  for(let h=0;h<=Math.min(U[w],C(w)-p,Math.floor(S/2));h++){
   let q=Math.min(V,S-2*h,X);
   let int=Math.min(C(x)+Math.min(x>>1,C(x)-g),Math.floor((X-q)/2));
   Emax=Math.max(Emax,h+q+int);
  }
  const demand=3*u-2*w-total;
  if(Emax>=demand)rows.push({mask,w,Emax,demand});
 }
 return rows;
}

function exact(n,u,E,L){
 const U=[0,0,1,2,4,5,7,9,12,14],C=(p)=>p*(p-1)/2;
 const ell=Array.from({length:n},()=>Array(n).fill(0));
 for(const [a,b] of E)ell[a][b]=ell[b][a]=1;
 const out=[],total=L.reduce((s,v)=>s+v,0),pick=(m,i)=>(m>>i)&1;
 for(const {mask,w,demand} of typed(n,u,E,L)){
  const P=[],N=[];for(let i=0;i<n;i++)(pick(mask,i)?P:N).push(i);
  const cap=L.map((v,i)=>v-pick(mask,i)),repeat=new Uint8Array(n),H=Array(n).fill(0);
  const S=P.flatMap((i,a)=>P.slice(a+1).filter(j=>!ell[i][j]).map(j=>[i,j]));
  const T=N.flatMap((i,a)=>N.slice(a+1).map(j=>[i,j]));
  const codeg=Array.from({length:n},()=>new Uint8Array(n));
  const bcap=()=>{let best=Infinity;for(let a=mask;;a=(a-1)&mask){
   let z=0;for(const i of P)if(!pick(a,i))z+=cap[i];
   for(const j of N)z+=Math.min(cap[j],P.filter(i=>pick(a,i)&&!ell[i][j]).length);
   best=Math.min(best,z);if(!a)return best;
  }};

  function tail(k,m){
    if(m+bcap()>=demand)return true;
    if(k===T.length)return false;
    if(m+T.length-k+Math.floor(N.filter(i=>!repeat[i]).length/2)+bcap()<demand)return false;
    const [a,b]=T[k];
    for(let take=Math.min(2,cap[a],cap[b]);take>=0;take--){
      if(take===2&&(ell[a][b]||repeat[a]||repeat[b]))continue;
      cap[a]-=take;cap[b]-=take;if(take===2)repeat[a]=repeat[b]=1;
      const ok=tail(k+1,m+take);
      cap[a]+=take;cap[b]+=take;if(take===2)repeat[a]=repeat[b]=0;
      if(ok)return true;
    }return false;
  }
  function simple(k,m){
   if(k===S.length||m===U[w])return tail(0,m);
   const [a,b]=S[k];if(cap[a]&&cap[b]&&!(H[a]&H[b])){
    const X=P.filter(i=>pick(H[a],i)),Y=P.filter(i=>pick(H[b],i));
    if(!X.some(i=>codeg[i][b]>=2)&&!Y.some(i=>codeg[i][a]>=2)){
      for(const i of X){codeg[i][b]++;codeg[b][i]++;}for(const i of Y){codeg[i][a]++;codeg[a][i]++;}
      H[a]^=1<<b;H[b]^=1<<a;cap[a]--;cap[b]--;
      const ok=simple(k+1,m+1);
      H[a]^=1<<b;H[b]^=1<<a;cap[a]++;cap[b]++;
      for(const i of X){codeg[i][b]--;codeg[b][i]--;}for(const i of Y){codeg[i][a]--;codeg[a][i]--;}
      if(ok)return true;
    }
   }return simple(k+1,m);
  }
  if(simple(0,0))out.push(mask);
 }return out;
}

const link=[[0,1],[1,2],[3,4],[5,6]], cap=[7,6,7,7,7,7,7];
const stats=[];
for(let total=1;total<=3;total++){
 let count=0,excluded=0;
 function scan(A,k){
  if(A.length===7){
   if(k!==0)return;
   count++;
   const got=exact(7,24,link,cap.map((v,i)=>v-A[i])).length===0;
   const predicted=total===3 && (A.includes(3)||A.slice(0,3).includes(2));
   if(got!==predicted)throw Error(A.join(""));
   if(got)excluded++;
   return;
  }
  for(let j=0;j<=k;j++)scan([...A,j],k-j);
 }
 scan([],total);stats.push([count,excluded]);
}
if(JSON.stringify(stats)!=="[[7,0],[28,0],[84,25]]")throw Error("profile count");
