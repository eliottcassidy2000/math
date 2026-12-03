"use strict";
const A=require("node:assert/strict");
function classes49(){
 function strong(a){const n=a.length,all=(1<<n)-1;for(let rev=0;rev<2;rev++){let mask=1;while(true){let next=mask;for(let i=0;i<n;i++)if(mask>>i&1)next|=rev?(all^a[i]^(1<<i)):a[i];if(next===mask)break;mask=next;}if(mask!==all)return false;}return true;}
 function canonical(a){
  const n=a.length,all=(1<<n)-1, p=[];let count=0,best=null,bestPaths=[];
  const memo=new Int16Array(n*(1<<n)).fill(-1);
  function ways(v,S){if(S===0)return 1;let k=v*(1<<n)+S;if(memo[k]>=0)return memo[k];let adj=a[v]&S,out=0;while(adj&&out<=49){let b=adj&-adj;adj^=b;out+=ways(31-Math.clz32(b),S^b);}return memo[k]=Math.min(50,out);}
  for(let i=0;i<n;i++)count+=ways(i,all^(1<<i));if(count>49)return;
  function visit(v,S){p.push(v);if(!S){let z=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z.push(String(a[p[i]]>>p[j]&1));let w=z.join("");if(best===null||w<best){best=w;bestPaths=p.slice();}}else {let adj=a[v]&S;while(adj){let b=adj&-adj;adj^=b;visit(31-Math.clz32(b),S^b);}}p.pop();}
  for(let i=0;i<n;i++)visit(i,all^(1<<i));return {best,count,rows:bestPaths.map(i=>bestPaths.reduce((t,j,k)=>t|((a[i]>>j&1)<<k),0))};
 }
 function packs(a){const n=a.length,cycles=[];function step(v,s,m,l){if(l>=3&&l%2===1&&(a[v]>>s&1))cycles.push(m);for(let w=s+1;w<n;w++)if(!(m>>w&1)&&(a[v]>>w&1))step(w,s,m|1<<w,l+1);}for(let v=0;v<n;v++)step(v,v,1<<v,1);let pack=[1];function add(i,m,d){if(d)pack[d]=(pack[d]||0)+1;for(let j=i;j<cycles.length;j++)if(!(m&cycles[j]))add(j+1,m|cycles[j],d+1);}add(0,0,0);return {tri:cycles.filter(x=>x.toString(2).replaceAll("0","").length===3).length,p5:cycles.filter(x=>x.toString(2).replaceAll("0","").length===5).length,pack};}
 let L=[{rows:[2,4,1],count:3}];const summary=[],witness=[];
 while(L.length){
  const n=L[0].rows.length;summary.push([n,L.length,L.filter(x=>x.count===49).length]);for(let x of L)if(x.count===49)witness.push({n,rows:x.rows,...packs(x.rows)});
  const next=new Map();for(const t of L)for(let m=1;m<(1<<n)-1;m++){
   const a=t.rows.map((v,i)=>v|((m>>i&1)?0:1<<n)).concat(m);
   if(strong(a)){const r=canonical(a);if(r&&!next.has(r.best))next.set(r.best,r);}
  }
  L=[...next.values()];
 }
 return {summary,witness};
}
function h(a){const n=a.length,N=1<<n,all=N-1,T=new Uint32Array(N*n);
 for(let j=0;j<n;j++)T[(1<<j)*n+j]=1;
 for(let s=1;s<N;s++){let xs=s;while(xs){let x=xs&-xs;xs^=x;let j=31-Math.clz32(x),v=T[s*n+j],ys=a[j]&(all^s);if(v)while(ys){let y=ys&-ys;ys^=y;T[(s|y)*n+31-Math.clz32(y)]+=v;}}}
 return a.reduce((z,x,i)=>z+T[all*n+i],0);
}
function strong(a){let u=1,v=1;const A=(1<<a.length)-1;for(let t=0;t<a.length;t++)for(let i=0;i<a.length;i++){if(u>>i&1)u|=a[i];if(v>>i&1)v|=A^a[i]^(1<<i);}return u===A&&v===A;}

function small(){
let max=[],w49;
for(let n=3;n<=7;n++){
 const free=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)free.push([i,j]);
 let hi=0,total49=0;
 for(let m=0;m<1<<free.length;m++){
  let a=Array.from({length:n},(_,i)=>i+1<n?1<<(i+1):0);
  free.forEach(([i,j],k)=>{if(m>>k&1)a[j]|=1<<i;else a[i]|=1<<j;});
  const H=h(a);hi=Math.max(hi,H);
  if(H===49){total49++;if(!w49){for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    let b=a.slice();b[i]^=1<<j;b[j]^=1<<i;
    if(h(b)===51)w49={a,b,flip:[i,j]};
  }}}
 }
 max.push([n,hi,total49]);
}
return {max,w49};
}

function proper(a) {
 for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++){
  if(i===j)A.equal(a[i]>>i&1,0);
  else A.equal((a[i]>>j&1)+(a[j]>>i&1),1);
 }
}
const S=small();A.deepEqual(S.max,[[3,3,0],[4,5,0],[5,15,0],[6,45,0],[7,189,343]]);
const H=classes49();A.deepEqual(H.summary,[[3,1,0],[4,1,0],[5,6,0],[6,35,0],[7,38,7],[8,6,1]]);
const prev=[210,140,233,33,174,195,26,72],next=[210,140,233,97,174,195,18,72];
for(const a of [prev,next,S.w49.a,S.w49.b])proper(a);
A.deepEqual([h(prev),h(next),h(S.w49.a),h(S.w49.b)],[441,443,49,51]);
A.deepEqual(prev.map((a,i)=>a^next[i]),[0,0,0,64,0,0,8,0]);
A.ok(strong(prev));A.ok(strong(next));
function packs(a){
 const C=[];function dfs(p,s){if(p.length>=3&&p.length%2&&(a[p.at(-1)]>>p[0]&1))C.push([s,p.length]);for(let j=p[0]+1;j<a.length;j++)if((a[p.at(-1)]>>j&1)&&!(s>>j&1))dfs(p.concat(j),s|1<<j);}
 for(let i=0;i<a.length;i++)dfs([i],1<<i);
 let c=[3,5,7].map(k=>C.filter(([,l])=>l===k).length);let P=0;
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!(C[i][0]&C[j][0]))P++;
 return [...c,P];
}
A.deepEqual([packs(prev),packs(next),packs(S.w49.a),packs(S.w49.b)],[[16,50,62,46],[16,48,63,47],[7,10,3,2],[7,7,3,4]]);

function fAndG(a,a0){
 const n=a.length,N=1<<n,full=N-1,mark=1<<a0;
 // Endpoint-sensitive DP on every labelled induced subset.
 const dp=new Int32Array(N*n);
 for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;
 for(let S=1;S<N;S++)for(let j=0;j<n;j++){
  let y=a[j]&(full^S),v=dp[S*n+j];if(v)while(y){let t=y&-y;y^=t;dp[(S|t)*n+31-Math.clz32(t)]+=v;}
 }
 const paths=S=>S?a.reduce((r,_,j)=>r+dp[S*n+j],0):1;
 const back=a.map((v,j)=>full^v^1<<j);
 const from=new Int32Array(N*n);from[mark*n+a0]=1;
 for(let S=1;S<N;S++)for(let j=0;j<n;j++){
  let y=a[j]&(full^S),v=from[S*n+j];if(v)while(y){let t=y&-y;y^=t;from[(S|t)*n+31-Math.clz32(t)]+=v;}
 }
 let F=dp[full*n+a0],G=0;
 for(let Q=1;Q<N;Q++)if(Q&mark)G+=paths(full^Q)*a.reduce((r,_,j)=>r+from[Q*n+j],0);
 return [F,G];
}
for(let n=1;n<=5;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let m=0;m<1<<pairs.length;m++){
  const a=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(m>>k&1)a[i]|=1<<j;else a[j]|=1<<i;});
  for(let a0=0;a0<n;a0++){
   let [F,G]=fAndG(a,a0),delta=G-F;
   A.ok(delta>=0&&delta%2===0);A.equal(delta===0,a[a0]===0);
   if(delta===2)A.ok(h(a)===1||h(a)===3);
   const b=a.map(v=>v|1<<n).concat(0);b[a0]^=1<<n;b[n]=1<<a0;
   A.equal(h(b)-h(a),delta);
  }
 }
}
function gg(x,y){return y?gg(y,x%y):x;}
function euclid(c){const a=[];for(let m=2;m*m<c;m++)for(let n=1;n<m;n++)if(m*m+n*n===c&&gg(m,n)===1&&(m-n)%2===1)a.push([m*m-n*n,2*m*n,c]);return a;}
A.deepEqual(euclid(25),[[7,24,25]]);
A.deepEqual(euclid(221),[[21,220,221],[171,140,221]]);
A.deepEqual([euclid(49),euclid(443)],[[],[]]);
A.ok(Array.from({length:20},(_,i)=>i+2).every(x=>443%x));
console.log({max:S.max,cores:H.summary,smallSwitch:S.w49,largeSwitch:{prev,next}});
