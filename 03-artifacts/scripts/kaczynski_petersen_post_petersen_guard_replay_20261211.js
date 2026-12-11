// All integers are exact bit masks here; at most 21 edges and rank 8.
// Run with: node kaczynski_petersen_post_petersen_guard_replay_20261211.js
function candidates(n,g,emit){
 const A=Array.from({length:n},()=>new Int8Array(n)),E=[],d=Array(n).fill(3);
 function add(u,v){ A[u][v]=A[v][u]=1;E.push([u,v]);d[u]--;d[v]--}
 function rm(u,v){ A[u][v]=A[v][u]=0;E.pop();d[u]++;d[v]++}
 for(let i=0;i<g;i++)add(i,(i+1)%g);
 for(let i=0;i<g;i++)add(i,g+i);
 function good(u,v){
  let seen=1<<u, cur=seen;
  for(let z=1;z<=g-2;z++){let next=0;for(let a=0;a<n;a++)if(cur>>a&1){for(let b=0;b<n;b++)if(A[a][b])next|=1<<b}
    if(next>>v&1)return false;cur=next&~seen;seen|=next;if(!cur)break;}
  return true;
 }
 let count=0,dead=0;
 function go(u){
  while(u<n&&!d[u])u++;
  if(u===n){count++;emit(n,E.slice());return}
  if(d[u]>n-1-u){dead++;return}
  function pick(v){
    if(!d[u]){go(u+1);return;}
    if(n-v<d[u])return;
    for(let w=v;w<n;w++)if(d[w]>0&&good(u,w)){add(u,w);pick(w+1);rm(u,w)}
  }
  pick(u+1)
 }
 go(g);return {n,g,count,dead}
}function checkGuard(v,E){let ds=Int16Array.from({length:v},(_,i)=>i);const rt=i=>ds[i]===i?i:rt(ds[i]);let tree=[],ct=[];for(const [i,[a,b]] of E.entries()){let x=rt(a),y=rt(b);if(x!==y){ds[x]=y;tree.push(i)}else ct.push(i)}const masks=ct.map(i=>{const [a,b]=E[i];let seen=new Set;function path(x){if(x===b)return 0;seen.add(x);for(const j of tree){const [u,v]=E[j];const p=u===x?v:v===x?u:-1;if(p>=0&&!seen.has(p)){let q=path(p);if(q!==false)return (1<<j)^q}}return false}return (1<<i)^path(a)});let bad=[],pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};for(let c=1;c<1<<ct.length;c++){let m=0;for(let j=0;j<ct.length;j++)if(c>>j&1)m^=masks[j];let used=0;for(let j=0;j<E.length;j++)if(m>>j&1)used|=1<<E[j][0]|1<<E[j][1];let seen=used&-used,old=0;while(seen!==old){old=seen;for(let j=0;j<E.length;j++)if(m>>j&1){let b=1<<E[j][0]|1<<E[j][1];if(seen&b)seen|=b}}if(used!==seen)bad.push(c)}let gs=[];return {v,rank:ct.length,bad,gs, masks,ct}}
function inflate(v,E,i){let k=-1;let R=E.map(([a,b])=>{if(a!==i&&b!==i)return[a,b];k++;return[a===i?(k? v+k-1:i):a,b===i?(k?v+k-1:i):b]});return [...R,[i,v],[i,v+1],[v,v+1]]}function two(b){let N=1<<b.rank,pop=x=>{let r=0;for(;x;x&=x-1)r^=1;return r};for(let u=1;u<N;u++){let P=new Int16Array(b.rank),ok=true;for(let v of b.bad){if(pop(u&v))continue;v|=N;let k=b.rank-1;while(k>=0){if(!(v>>k&1)){k--;continue}if(P[k]){v^=P[k];k--;continue}P[k]=v;break}if(k<0&&v){ok=false;break}}if(ok){let w=0;for(let k=0;k<b.rank;k++)if(P[k]&&pop(P[k]&w)!==((P[k]>>b.rank)&1))w^=1<<k;return [u,w]}}return null}
function oneCount(b){
 let z=0;const odd=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
 for(let u=1;u<(1<<b.rank);u++)if(b.bad.every(x=>odd(x&u)))z++;
 return z;
}
const out=[];
for(const [n,g] of [[10,5],[12,5],[12,6],[14,5],[14,6]]){
 let one=0, twoCount=0, histogram={};
 let result=candidates(n,g,(n,E)=>{
   const b=checkGuard(n,E);
   if(oneCount(b))one++;
   if(two(b))twoCount++;
   histogram[b.bad.length]=(histogram[b.bad.length]??0)+1;
 });
 out.push({n,g,nGraphs:result.count,one,two:twoCount,histogram});
}
const expected=[[1,1,1],[20,0,20],[0,0,0],[2640,0,0],[2,0,0]];
const actual=out.map(row=>[row.nGraphs,row.one,row.two]);
if(JSON.stringify(actual)!==JSON.stringify(expected)) throw Error(JSON.stringify(actual));
console.log(JSON.stringify(out));
