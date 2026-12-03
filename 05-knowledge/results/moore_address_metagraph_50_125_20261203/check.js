
const c=(a,b)=>[1,2].includes((b-a+5)%5);
const D=(a,b)=>Math.floor(a/5)===Math.floor(b/5)?c(a%5,b%5):a<b;
function covers(n,win){
  const M=1<<n, dp=new Int32Array(M*n*n), hist=Array(n).fill(0n);
  for(let i=0;i<n;i++)dp[((1<<i)*n+i)*n]=1;
  for(let m=1;m<M;m++) for(let i=0;i<n;i++)if(m>>i&1){
    const at=(m*n+i)*n;
    if(m===M-1){for(let k=0;k<n;k++)hist[k]+=BigInt(dp[at+k]);continue}
    for(let j=0;j<n;j++)if(!(m>>j&1)){
      const e=win(i,j)?0:1, dest=(((m|(1<<j))*n+j)*n)+e;
      for(let k=0;k<n-e;k++)dp[dest+k]+=dp[at+k];
    }
  }
  const bin=(n,k)=>{let m=1n;for(let j=1;j<=k;j++)m=m*BigInt(n-j+1)/BigInt(j);return m};
  return [0n,...hist.map((_,cuts)=>hist.slice(0,cuts+1).reduce((a,h,bad)=>a+h*bin(n-1-bad,cuts-bad),0n))];
}
function hpJoin(R){
  const n=R.length-1,B=n+1,S=[1,B,B*B,B**3,B**4],L=B**5;
  const tab=Array.from({length:5},()=>Array(L).fill(0n));
  for(let i=0;i<5;i++)tab[i][S[i]]=1n;
  let total=0n;
  for(let t=1;t<L;t++){
    const r=S.map(s=>Math.floor(t/s)%B);
    if(r.every(x=>x>0))total+=tab.reduce((a,v)=>a+v[t],0n)*r.reduce((a,x)=>a*R[x],1n);
    for(let i=0;i<5;i++)if(tab[i][t])for(let j=0;j<5;j++)if(c(i,j)&&r[j]<n)tab[j][t+S[j]]+=tab[i][t];
  }
  return total;
}
const stringify=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?v.toString():v);

function coversJoin(R){
 const n=R.length-1,B=n+1,S=[1,B,B*B,B**3,B**4],L=B**5,K=5*n;
 const pow=Array.from({length:K+1},(_,j)=>BigInt(j));
 const tab=Array.from({length:5},()=>Array(L));
 for(let i=0;i<5;i++)tab[i][S[i]]=[1n];
 const bin=(n,k)=>{let m=1n;for(let j=1;j<=k;j++)m=m*pow[n-j+1]/pow[j];return m};
 const conv=(x,y)=>{const z=Array(x.length+y.length-1).fill(0n);for(let j=0;j<x.length;j++)if(x[j])for(let k=0;k<y.length;k++)z[j+k]+=x[j]*y[k];return z};
 const loc=R.map((v,r)=>r===0?[]:R.slice(r).map((v,j)=>v*bin(r+j-1,r-1)));
 let out=Array(K).fill(0n);
 for(let t=1;t<L;t++){
   const r=S.map(s=>Math.floor(t/s)%B), w=[];
   for(let i=0;i<5;i++)if(tab[i][t]){
      const a=tab[i][t];
      for(let j=0;j<5;j++)if(j!==i&&r[j]<n){
         const dst=t+S[j], b=tab[j][dst]??(tab[j][dst]=Array(a.length+1).fill(0n));
         while(b.length<a.length+1)b.push(0n);
         for(let k=0;k<a.length;k++){b[k+1]+=a[k];if(c(i,j))b[k]+=a[k];}
      }
      for(let k=0;k<a.length;k++)w[k]=(w[k]??0n)+a[k];
   }
   if(w.length&&r.every(x=>x>0)){
       let p=w;for(let k of r)p=conv(p,loc[k]);
       for(let k=0;k<p.length;k++)out[k]+=p[k];
   }
 }
 return [0n,...out];
}
function hpLayer(R){
 const n=R.length-1,B=n+1,L=B**4,S=[1,B,B**2,B**3,0],K=5*n;
 let total=0n; let cur=Array.from({length:5},()=>Array(L)), nxt=Array.from({length:5},()=>Array(L));
 // Fix the starting color to 0; symmetry multiplies the final answer by 5.
 cur[0][1]=1n;
 for(let t=1;t<K;t++){
   for(let a=0;a<=n;a++)for(let b=0;b<=n;b++)for(let q=0;q<=n;q++){
     const part=t-a-b-q;
     const fix=a+B*b+B*B*q;
     for(let e=Math.max(0,part-n);e<=Math.min(n,part);e++){
       const v=[a,b,q,e,part-e], ix=fix+S[3]*e; if(v.every(x=>x>0)){ const w=cur.reduce((acc,x)=>acc+(x[ix]??0n),0n); if(w)total+=w*v.reduce((acc,x)=>acc*R[x],1n); }
       for(let i=0;i<5;i++){
         const x=cur[i][ix]; if(x===undefined)continue;
         cur[i][ix]=undefined;
         for(let k=1;k<=2;k++){const j=(i+k)%5;if(v[j]<n){
           const iy=ix+S[j];nxt[j][iy]=(nxt[j][iy]??0n)+x;
         }}
       }
     }
   }
   [cur,nxt]=[nxt,cur];
 }
 return 5n*(total+cur.reduce((a,x)=>a+(x[L-1]??0n),0n)*R[n]**5n);
}

const check=(x,m)=>{if(!x)throw Error(m)};
const r5=covers(5,c), r10=covers(10,D), r25=coversJoin(r5), h50=hpJoin(r10);
check(r25[1]===hpJoin(r5)&&r25[1]===hpLayer(r5),"25-board independent recurrence");
check(h50===hpLayer(r10),"50-board independent recurrence");
check(h50===92399482252952274875142940162816144252512744140625n,"50 count");
check(r25[25]===Array.from({length:25},(_,j)=>BigInt(j+1)).reduce((a,x)=>a*x,1n),"all singletons");
function moore(n,k,edge){
 const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&edge(i,j)?1:0));
 for(let i=0;i<n;i++){
  check(a[i].reduce((x,y)=>x+y,0)===k,"degree");
  for(let j=0;j<n;j++){
   check(a[i][j]===a[j][i],"symmetry");
   if(i!==j)check(a[i].reduce((x,y,l)=>x+y*a[j][l],0)===1-a[i][j],"wedge");
  }
 }
}
let duads=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)duads.push((1<<i)|(1<<j));
moore(10,3,(i,j)=>(duads[i]&duads[j])===0);
moore(50,7,(s,t)=>{
 if(s>=25&&t<25)return hs(t,s);
 return hs(s,t);
});
function hs(s,t){
 const i=Math.floor(s/5)%5,j=Math.floor(t/5)%5,x=s%5,y=t%5;
 if(s<25&&t>=25)return (5+y-x-i*j%5)%5===0;
 return i===j&& (s<25?[1,4]:[2,3]).includes((5+y-x)%5);
}
if(!globalThis.process?.argv?.includes("--fast")){
 const h125=hpLayer(r25);
 check(h125===24580402758231340625431983117963546260560028178638132202618685643524720035891041938222991896130329925108712095843448829686404042566056866764600499532571993768215179443359375n,"125 count");
 console.log("125 tilings",String(h125/5n**31n));
}
console.log("50 tilings",String(h50/5n**11n));
