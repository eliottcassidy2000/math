function scan(N,D) {
 const m=new Uint8Array(N),p=[];
 for(let j=2;j<N;j++)if(!m[j]){if(j>2)p.push(j);for(let k=j*j;k<N;k+=j)m[k]=1}
 const a=p.slice(1).map((x,i)=>(x-p[i])/2);
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function S(t,i){let lo=Infinity,hi=-Infinity,g=0,b=0;
  for(let j=0;j<=t;j++){const x=a[i+j];lo=Math.min(lo,x);hi=Math.max(hi,x);g=gcd(g,x-a[i]);if((j&t)===j)b^=x}
  return !g?[0,0,0]:[(b&(g&-g))?g:0,2*g,hi-lo];
 }
 const has=([r,q,h],x)=>x>=r&&x<=h&&(!q?x===r:(x-r)%q===0);
 let count=0,best=0,first={},counts={},source={}, actualZero={};
 for(let t=1;t<=D;t++)for(let i=0;i+3+t<a.length;i++){
  const A=S(t,i),B=S(t,i+3);if(A[0]||B[0]||(A[1]&&A[1]<=A[2])||(B[1]&&B[1]<=B[2]))continue;
  const F=[S(t,i+1),S(t,i+2),S(t+1,i),S(t+1,i+2),S(t+2,i),S(t+2,i+1)];
  if(!has(S(t+1,i+1),0))continue; const U=S(t+3,i);if(!has(U,0))continue;
  const C=[];for(let x=0;x<=Math.min(...F.map(s=>s[2]));x++)if(F.every(f=>has(f,x)))C.push(x);
  if(!C.length)continue;count++;
  const q=U[1],H=U[2],b=new Map(); let L=1;
  if(q)for(const x of C) {const r=x%q; if(!b.has(r))b.set(r,[]); b.get(r).push(x);}
  for(const xs of b.values())for(let lo=0,hi=0;hi<xs.length;hi++){while(xs[hi]-xs[lo]>H)lo++;L=Math.max(L,hi-lo+1);}
  if(L>1){let w=a.slice(i,i+t+4);for(let s=0;s<t;s++)w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));if(w[1]===w[2]){actualZero[L]??={p:p.slice(i,i+t+5),t,w,C,U};}} counts[L]=(counts[L]??0)+1;best=Math.max(best,L);
  if(!first[L]||p[i]<first[L].p[0])first[L]={p:p.slice(i,i+t+5),t,C,U};
 }
 return {count,best,first,counts,actualZero};
}
// Also check the exact arithmetic in the family with arbitrarily many keys.
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function centered(a) {
 const t=a.length-1, g=a.reduce((h,x)=>gcd(h,x-a[0]),0);
 const b=a.reduce((s,x,j)=>(j&t)===j?s^x:s,0);
 return [g&&(b&(g&-g))?g:0,2*g,Math.max(...a)-Math.min(...a)];
}
for(let k=1;k<=200;k++){
 const L=2*k+1,a=[2,L,2,L+1,3,L+1];
 const [hi,lo]=[centered(a.slice(0,3)),centered(a.slice(3))];
 if(hi[0]||lo[0]||hi[1]<=hi[2]||lo[1]<=lo[2])throw Error("endpoint");
 const charts=[[2,1],[2,2],[3,0],[3,2],[4,0],[4,1]];
 const f=charts.map(([t,i])=>centered(a.slice(i,i+t+1)));
 if(f.some(([r,q,h])=>r!==1||q!==2||h<L-2)||f[0][2]!==L-1)throw Error("shared heights");
 const q=centered(a.slice(1,5)),u=centered(a);
 if(q[0]||u[0]||u[1]!==2||u[2]!==L-1)throw Error("difference/apex");
}
const a=scan(1000000,48);
if(JSON.stringify(a.counts)!==JSON.stringify({1:154,2:71,3:46,4:32,5:11,6:5,7:2,8:1}))throw Error("census");
if(Math.max(...Object.keys(a.actualZero).map(Number))!==5)throw Error('actual zero census');
console.log(JSON.stringify(a,null,2));
