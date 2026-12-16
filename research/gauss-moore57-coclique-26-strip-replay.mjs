function solve() {
const out=[];
const ms=[[[1,2],[3,4]],[[1,3],[2,4]],[[1,4],[2,3]]],ps=[[2,1,4,3],[2,3,4,1]];
for(const p of ps)for(const mp of ms){
let r=[0,5],c=[5,0];for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i||j){r.push(i);c.push(j)}
const at=(i,j)=>r.findIndex((x,a)=>x===i&&c[a]===j);
const X=p.map((_,i)=>at(i+1,i+1)),Y=p.map((j,i)=>at(i+1,j));
const isX=new Set(X),isY=new Set(Y);const bit=r.map((_,i)=>1<<i);
let N=r.map(()=>0),R=r.map(()=>0),C=r.map(()=>0);
function put(i,j){N[i]^=bit[j];N[j]^=bit[i];R[i]^=1<<r[j];R[j]^=1<<r[i];C[i]^=1<<c[j];C[j]^=1<<c[i]}
[...X.map(x=>[0,x]),...Y.map(y=>[1,y]),[0,1]].forEach(([i,j])=>put(i,j));
let tests=0,nodes=0,sol=null;
function legal(i,j){
if(r[i]===r[j]||c[i]===c[j] || ((R[i]>>r[j])&1)||((R[j]>>r[i])&1)||((C[i]>>c[j])&1)||((C[j]>>c[i])&1))return false;
if(N[i]&N[j])return false;
let k=N[i];while(k){let b=k&-k;k^=b;let a=31-Math.clz32(b);if(N[a]&N[j])return false;}
return true
}
let boxes=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
const cut=mp.some(([a,b])=>a===i&&b===j);
const U=r.map((x,k)=>x===i&&!(cut&&isY.has(k))?k:-1).filter(x=>x>=0),V=r.map((x,k)=>x===j&&!(cut&&isY.has(k))?k:-1).filter(x=>x>=0);
const W=U.filter(x=>!(N[x]&V.reduce((v,y)=>v|bit[y],0))),Z=V.filter(x=>!(N[x]&U.reduce((v,y)=>v|bit[y],0)));let offers=[];
function make(k,a,left){if(k===W.length){offers.push(a);return}for(const y of left)if(legal(W[k],y)&&!((isX.has(W[k])&&isY.has(y))||(isY.has(W[k])&&isX.has(y))))make(k+1,[...a,[W[k],y]],left.filter(z=>z!==y))}
make(0,[],Z);boxes.push(offers);
}
function ok(M){for(let k=0;k<M.length;k++){const [i,j]=M[k];if(!legal(i,j)){for(let l=0;l<k;l++)put(...M[l]);return false}put(i,j)}
for(const e of M)put(...e);return true;}
function dfs(B){nodes++;if(!B.length){sol=N.slice();return true}
let z=-1,V=null;for(let j=0;j<B.length;j++){const w=B[j].filter(ok);tests+=B[j].length;if(!w.length)return false;if(!V||w.length<V.length){z=j;V=w;}}
const next=B.filter((_,i)=>i!==z);for(const M of V){for(const e of M)put(...e);
if(dfs(next))return true;for(const e of M)put(...e)}return false;
}
const ids=[
[5,6],[4,5,6],[4,5,6],[4,5,7],[4,5,6],[4,5,6]
][out.length];
if(dfs(ids.map(i=>boxes[i])))throw Error("unexpected compatible strips");
out.push({p,mp,ids,offers:ids.map(i=>boxes[i].length),nodes,tests});
}
return out;
}
emit(solve());
function emit(x){console.log(JSON.stringify(x));}
