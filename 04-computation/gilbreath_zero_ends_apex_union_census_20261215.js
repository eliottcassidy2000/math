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
 let count=0,best=0,first={},counts={},source={}, actualZero={},unionCounts={},unionExamples={};
 for(let t=1;t<=D;t++)for(let i=0;i+3+t<a.length;i++){
  const A=S(t,i),B=S(t,i+3);if(A[0]||B[0]||(A[1]&&A[1]<=A[2])||(B[1]&&B[1]<=B[2]))continue;
  const F=[S(t,i+1),S(t,i+2),S(t+1,i),S(t+1,i+2),S(t+2,i),S(t+2,i+1)];
  if(!has(S(t+1,i+1),0))continue; const U=S(t+3,i);if(!has(U,0))continue;
  const C=[];for(let x=0;x<=Math.min(...F.map(s=>s[2]));x++)if(F.every(f=>has(f,x)))C.push(x);
  if(!C.length)continue;count++;
  const q=U[1],H=U[2],b=new Map(); let L=1;
  if(q)for(const x of C) {const r=x%q; if(!b.has(r))b.set(r,[]); b.get(r).push(x);}
  for(const xs of b.values())for(let lo=0,hi=0;hi<xs.length;hi++){while(xs[hi]-xs[lo]>H)lo++;L=Math.max(L,hi-lo+1);}
  if(L>1){let w=a.slice(i,i+t+4);for(let s=0;s<t;s++)w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));if(w[1]===w[2]){actualZero[L]??={p:p.slice(i,i+t+5),t,w,C,U};}} 
  const good=new Set([0]), X=F[0],Y=F[1],mid=S(t+1,i+1);
  for(let x=0;x<=X[2];x++)if(has(X,x)&&has(F[2],x))
    for(let y=0;y<=Y[2];y++)if(has(Y,y)&&has(F[3],y)){
      const d=Math.abs(x-y);if(!has(mid,d))continue;
      const l=Math.abs(x-d),r=Math.abs(y-d),v=Math.abs(l-r);
      if(has(F[4],l)&&has(F[5],r)&&has(U,v))good.add(v);
    }
  let adj=C.map(x=>C.map(y=>{const v=Math.abs(x-y);return has(U,v)&&!good.has(v);}));
  const ord=C.map((x,j)=>j).sort((a,b)=>adj[b].filter(Boolean).length-adj[a].filter(Boolean).length);
  const bank=new Array(C.length).fill(-1);
  function ok(j,k,used) {if(j===ord.length)return true; const v=ord[j];
    for(let b=0;b<Math.min(k,used+1);b++)if(ord.slice(0,j).every(w=>bank[w]!==b||!adj[v][w])){
      bank[v]=b;if(ok(j+1,k,Math.max(used,b+1)))return true;bank[v]=-1;
    }return false;}
  let keys=1;while(!ok(0,keys,0))keys++;
  unionCounts[keys]=(unionCounts[keys]??0)+1;unionExamples[keys]??={p:p.slice(i,i+t+5),t,C,U,good:[...good]};
  counts[L]=(counts[L]??0)+1;
best=Math.max(best,L);
  if(!first[L]||p[i]<first[L].p[0])first[L]={p:p.slice(i,i+t+5),t,C,U};
 }
 return {count,best,first,counts,actualZero,unionCounts,unionExamples};
}

const r=scan(1000000,48);if(JSON.stringify(r.unionCounts)!==JSON.stringify({1:278,2:44}))throw Error("unexpected apex-union census");
console.log(JSON.stringify({unionCounts:r.unionCounts,unionExamples:r.unionExamples},null,2));
