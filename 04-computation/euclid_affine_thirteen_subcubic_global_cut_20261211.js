// Extends Kaczynski's cubic affine census: https://github.com/eliottcassidy2000/math/commit/ace5f605793f6e72cfcad21c031634a8f4e92d23
// BFS labels, verified isomorphism deduplication and difference filter.
function bfsCubic(n,emit){
 const A=Array.from({length:n},()=>new Int8Array(n)),E=[],d=Array(n).fill(3);
 function add(u,v){A[u][v]=A[v][u]=1;E.push([u,v]);d[u]--;d[v]--}
 function rm(u,v){A[u][v]=A[v][u]=0;E.pop();d[u]++;d[v]++}
 let count=0,stop=false;
 function go(u,next){
  while(u<next&&!d[u])u++;
  if(u>=next){if(next===n){count++;if(emit(E))stop=true;}return;}
  function finish(v){if(stop)return;const r=d[u];if(r<=n-next){for(let j=0;j<r;j++)add(u,next+j);go(u+1,next+r);for(let j=r-1;j>=0;j--)rm(u,next+j)}
    if(r>0)for(let j=v;j<next;j++)if(d[j]>0&&!A[u][j]){add(u,j);finish(j+1);rm(u,j);if(stop)return}
  }
  finish(u+1)
 }
 go(0,1);return count;
}
function fingerprint(E,n){let A=Array(n).fill(0);for(let[a,b]of E){A[a]|=1<<b;A[b]|=1<<a} const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};let seq=[];
for(let i=0;i<n;i++){let levels=[],p=1<<i,seen=p;while(p){let q=0,e=0;for(let x=p;x;x&=x-1){let j=31-Math.clz32(x&-x);q|=A[j];e+=pop(A[j]&p)}levels.push(pop(p)+'.'+(e>>1));p=q&~seen;seen|=p}seq.push(levels.join(':'))}
const norm=z=>{const U=[...new Set(z)].sort();return z.map(x=>U.indexOf(x));};let colors=norm(seq),ns;for(let t=0;t<5;t++){ns=[];for(let a=0;a<n;a++){const neigh=[];for(let j=0;j<n;j++)if(A[a]>>j&1)neigh.push(colors[j]);ns.push(colors[a]+':'+neigh.sort((a,b)=>a-b).join(','))}const C=norm(ns);if(C+''===colors+'')break;colors=C}return {key:seq.sort().join('|')+'#'+ns.sort().join('|'),A,colors}}
function equivalent({A,colors:ca},{A:B,colors:cb},n){let map=new Int16Array(n).fill(-1);function go(vis){if(vis===(1<<n)-1)return true;let u=-1,b=-1;
for(let i=0;i<n;i++)if(map[i]<0){let c=0;for(let j=0;j<n;j++)if(map[j]>=0)c+=(A[i]>>j)&1;if(c>b){u=i;b=c}}
for(let v=0;v<n;v++)if(!(vis>>v&1)&&ca[u]===cb[v]){let ok=true;for(let j=0;j<n;j++)if(map[j]>=0&&((A[u]>>j)&1)!==((B[v]>>map[j])&1)){ok=false;break}if(ok){map[u]=v;if(go(vis|1<<v))return true;map[u]=-1}}return false}return go(0)}
function checkGuard(v,E){let ds=Int16Array.from({length:v},(_,i)=>i);const rt=i=>ds[i]===i?i:rt(ds[i]);let tree=[],ct=[];for(const [i,[a,b]] of E.entries()){let x=rt(a),y=rt(b);if(x!==y){ds[x]=y;tree.push(i)}else ct.push(i)}const masks=ct.map(i=>{const [a,b]=E[i];let seen=new Set;function path(x){if(x===b)return 0;seen.add(x);for(const j of tree){const [u,v]=E[j];const p=u===x?v:v===x?u:-1;if(p>=0&&!seen.has(p)){let q=path(p);if(q!==false)return (1<<j)^q}}return false}return (1<<i)^path(a)});let bad=[],pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};for(let c=1;c<1<<ct.length;c++){let m=0;for(let j=0;j<ct.length;j++)if(c>>j&1)m^=masks[j];let used=0;for(let j=0;j<E.length;j++)if(m>>j&1)used|=1<<E[j][0]|1<<E[j][1];let seen=used&-used,old=0;while(seen!==old){old=seen;for(let j=0;j<E.length;j++)if(m>>j&1){let b=1<<E[j][0]|1<<E[j][1];if(seen&b)seen|=b}}if(used!==seen)bad.push(c)}let gs=[];return {v,rank:ct.length,bad,gs, masks,ct}}
function inflate(v,E,i){let k=-1;let R=E.map(([a,b])=>{if(a!==i&&b!==i)return[a,b];k++;return[a===i?(k? v+k-1:i):a,b===i?(k?v+k-1:i):b]});return [...R,[i,v],[i,v+1],[v,v+1]]}function two(b){let N=1<<b.rank,pop=x=>{let r=0;for(;x;x&=x-1)r^=1;return r};for(let u=1;u<N;u++){let P=new Int16Array(b.rank),ok=true;for(let v of b.bad){if(pop(u&v))continue;v|=N;let k=b.rank-1;while(k>=0){if(!(v>>k&1)){k--;continue}if(P[k]){v^=P[k];k--;continue}P[k]=v;break}if(k<0&&v){ok=false;break}}if(ok){let w=0;for(let k=0;k<b.rank;k++)if(P[k]&&pop(P[k]&w)!==((P[k]>>b.rank)&1))w^=1<<k;return [u,w]}}return null}
function affineByDiff(B,E,n){let N=1<<B.rank,S=[];const bad=new Set(B.bad);
for(let w=1;w<N;w++){if(bad.has(w))continue;let m=0,used=0;B.masks.forEach((b,i)=>{if(w>>i&1)m^=b});E.forEach(([a,b],i)=>{if(m>>i&1)used|=1<<a|1<<b});if(!E.some(([a,b],i)=>!(m>>i&1)&&(used>>a&1)&&(used>>b&1)))S.push(w)}
if(S.length<13)return null;
let D=new Uint16Array(N);for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)D[S[i]^S[j]]++;
function go(P,lo){
 if(P.length===16){let c={};for(let x of S){let y=Math.min(...P.map(p=>p^x));(c[y]??=[]).push(x)}let a=Object.values(c).find(q=>q.length>=13&&q.every(x=>!P.includes(x)));return a?{Q:a.slice(0,13),P}:null}
 for(let x=lo;x<N;x++){if(P.some(y=>D[x^y]<5||(x^y)<x))continue;let R=P.concat(P.map(y=>y^x));let a=go(R,x+1);if(a)return a}
 return null
}
return go([0],1)
}
function simple(n){let seen=new Map,ret=[];bfsCubic(n,G=>{let A=fingerprint(G,n),bin=seen.get(A.key);if(bin&&bin.some(B=>equivalent(A,B,n)))return false;if(!bin)seen.set(A.key,bin=[]);bin.push(A);ret.push(G.map(e=>e.slice()));return false});return ret}
const splitPair=(G,i,n)=>{let [a,b]=G[i];return G.filter((_,j)=>j!==i).concat([[a,n],[n,n+1],[n,n+1],[n+1,b]])};
let tests=0, found=[];
function trial(G,n,j){let [a,b]=G[j],H=G.filter((_,i)=>i!==j).concat([[a,n],[n,b]]);tests++;let A=affineByDiff(checkGuard(n+1,H),H,n+1);if(A){found.push({H,A});console.log('FOUND',JSON.stringify({H,A}));}}

function weighted(G,n){let F=fingerprint(G,n), W=Array.from({length:n},()=>new Uint8Array(n));for(let [a,b] of G){W[a][b]++;W[b][a]++}return{...F,W}}
function weq(A,B,n){const M=new Int8Array(n).fill(-1);function rec(mask,done){if(done===n)return true;let u=-1,b=-1;for(let i=0;i<n;i++)if(M[i]<0){let z=0;for(let j=0;j<n;j++)if(M[j]>=0)z+=A.W[i][j];if(z>b){u=i;b=z}}for(let v=0;v<n;v++)if(!(mask>>v&1)&&A.colors[u]===B.colors[v]){let ok=true;for(let j=0;j<n;j++)if(M[j]>=0&&A.W[u][j]!==B.W[v][M[j]]){ok=false;break}if(ok){M[u]=v;if(rec(mask|(1<<v),done+1))return true;M[u]=-1}}return false}
return rec(0,0)}
let by={2:[[[0,1],[0,1],[0,1]]]};for(let n=4;n<=12;n+=2){let seen=new Map;by[n]=[];
function save(G){let f=weighted(G,n),k=f.key+'#'+G.length;let arr=seen.get(k);if(!arr)seen.set(k,arr=[]);if(arr.some(b=>weq(f,b,n)))return;arr.push(f);by[n].push(G);}
for(let G of simple(n))save(G);
for(let G of by[n-2])for(let i=0;i<G.length;i++)save(splitPair(G,i,n-2));
console.log('cores',n,by[n].length);
}
for(let core of [8,10,12]){tests=0;let budget=13-core;for(let G of by[core]){let bins={};for(let i=0;i<G.length;i++){let key=G[i].slice().sort((a,b)=>a-b).join(',');(bins[key]??=[]).push(i);}
let mandatory=Object.values(bins).flatMap(x=>x.slice(1));
if(mandatory.length>budget)continue;
let left=G.map((_,j)=>j).filter(j=>!mandatory.includes(j));
function go(sel,i){if(sel.length===budget){let H=[],n=core;for(let [j,[a,b]] of G.entries()){if(sel.includes(j)){H.push([a,n],[n,b]);n++;}else H.push([a,b]);}
tests++;let A=affineByDiff(checkGuard(n,H),H,n);
if(A){found.push({H,A});console.log('FOUND',JSON.stringify({H,A}));}return;}
for(let k=i;k<left.length;k++)go(sel.concat(left[k]),k+1);
}
go(mandatory,0);
}
console.log('Tests',core,tests,'found',found.length);}
