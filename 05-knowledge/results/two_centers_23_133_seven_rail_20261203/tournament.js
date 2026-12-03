'use strict';

const assert=(x,m)=>{if(!x)throw Error(m)};
const idx=b=>31-Math.clz32(b);
function H(adj){
 const n=adj.length,N=1<<n,F=N-1, A=new Uint32Array(N*n);
 for(let i=0;i<n;i++)A[(1<<i)*n+i]=1;
 for(let m=1;m<F;m++){
  for(let x=m;x;){const p=x&-x;x^=p;const u=idx(p),a=A[m*n+u];if(!a)continue;
   for(let y=adj[u]&~m;y;){const q=y&-y;y^=q;A[(m|q)*n+idx(q)]+=a;}
  }
 }
 let h=0;for(let i=0;i<n;i++)h+=A[F*n+i];return h;
}
function frame(n,k){
 const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 if(j===i+1 || !(k&1))a[i]|=1<<j;else a[j]|=1<<i;
 if(j!==i+1)k>>=1;
 }
 return a;
}
function select(M,ord){
 return ord.map((u,i)=>ord.reduce((m,v,j)=>m|(((u===v?i<j:!!(M[u]&(1<<v)))?1:0)<<j),0));
}
function ext(M,msk){
const a=M.slice(),n=M.length;a.push(msk);for(let u=0;u<n;u++)if(!(msk&(1<<u)))a[u]|=1<<n;return a;
}
const range=n=>Array.from({length:n},(_,i)=>i);
const hist={},pairs=new Map();let a23=0,ports=0,edges=0;
for(let i=0;i<1024;i++){const a=frame(6,i);if(H(a)!==23)continue;a23++;for(let p=0;p<64;p++){const b=ext(a,p);if(H(b)!==133)continue;const w=range(6).filter(i=>p&(1<<i)).length;hist[w]=(hist[w]??0)+1;}}
for(let i=0;i<32768;i++){const a=frame(7,i);if(H(a)!==133)continue;for(let v=0;v<7;v++){const rem=range(7).filter(i=>i!==v);if(H(select(a,rem))!==19)continue;edges++;
for(const w of rem){
 const vals=[0]; for(let k=1;k<=4;k++) {const b=rem.concat(Array(k-1).fill(w));vals.push(H(select(a,b.concat(v)))-7*H(select(a,b)));}
 const c=[0,vals[1],(vals[2]-vals[1])/2,0,0];
 c[3]=(vals[3]-c[1]-6*c[2])/6;c[4]=(vals[4]-c[1]-14*c[2]-36*c[3])/24;
 assert(c.every(Number.isInteger),"integral");const s=c.join(",");pairs.set(s,(pairs.get(s)??0)+1);ports++;
}
}}
const c=Array.from(pairs).sort();
assert(a23===92&&JSON.stringify(hist)==='{"3":46}',"6→7 frames");
assert(ports===1596&&edges===266,"total");
assert(c.length===5,"profiles");
const P=[78,60,56,112,33,65,22],h=range(7).filter(i=>i!==0&&i!==6);
const q=[H(select(P,h)),H(select(P,h.concat(0))),H(select(P,h.concat(6))),H(P)];
assert(String(q)==="1,23,19,133","physical square");
function paths(L){return L.length===0?[[]]:L.flatMap(x=>paths(L.filter(y=>x!==y)).map(t=>[x,...t]));}
let insert=0, fresh=0;
for(const p of paths(range(7))){
 if(!p.slice(1).every((v,i)=>(P[p[i]]>>v)&1))continue;
 const j=p.indexOf(6);if(j===0||j===6||((P[p[j-1]]>>p[j+1])&1))insert++;else fresh++;
}
assert(insert===62&&fresh===71,"insertion split");
console.log({a23,hist,c,ports,edges,q,insert,fresh});

function pc(x){let r=0;for(;x;x&=x-1)r++;return r}
const out=[[1,1,0,0],[1,0,1,0]];
function coeff(orders){
let D=new Map();
for(const o of orders){
 const r=o.length,s=(1<<(r+1))-1;
 for(let a=1;a<=s;a++)for(let b=1;b<=s;b++)for(let c=1;c<=s;c++)for(let d=1;d<=s;d++){
  const x=[a,b,c,d];
  const slots=range(r+1).map(i=>range(4).filter(j=>x[j]&(1<<i)));
  let ok=o.every((v,i)=>{
   if(slots[i].length&&out[v][slots[i].at(-1)])return false;
   if(!slots[i].length&&i>0&&!(o[i-1]===0&&v===1))return false;
   if(slots[i+1].length&&!out[v][slots[i+1][0]])return false;
   return true;
  });
  if(ok){let k=x.map(pc).join("");D.set(k,(D.get(k)??0)+1);}
 }
}
return D;
}
const V=coeff([[0,1],[1,0]]),B=coeff([[1]]);
const D=new Map(Array.from(new Set([...V.keys(),...B.keys()])).map(k=>[k,(V.get(k)??0)-7*(B.get(k)??0)]));
assert(D.get("1111")===-20&&Array.from(D).every(([k,v])=>k==="1111"||v>0),"signed polynomial");
const linear=["2111","1211","1121","1112"].map(k=>D.get(k));
assert(String(linear)==="10,15,18,9","linear array");
function cycles(adj){
const q=adj.length, acc=[];
for(let u=0;u<q;u++){
 const p=[u];function D(m){const z=p.at(-1);if(p.length>=3&&p.length%2&&(adj[z]&(1<<u)))acc.push([m,p.length]);
  for(let v=u+1;v<q;v++)if(!(m&(1<<v))&&(adj[z]&(1<<v))){p.push(v);D(m|(1<<v));p.pop();}
 }D(1<<u);
}return acc;
}
const cy=cycles(P);
let counts={}, k2=0;
for(let i=0;i<cy.length;i++){
 const [m,r]=cy[i];counts[r]=(counts[r]??0)+1;
 for(let j=i+1;j<cy.length;j++)if(!(m&cy[j][0]))k2++;
}
const touching=cy.filter(([m])=>(m&65)===65).length;
assert(JSON.stringify(counts)==='{"3":12,"5":27,"7":11}'&&k2===8&&touching===30,"odd packs");
console.log({linear,coefficientTerms:D.size,cycleCounts:counts,k2,touching,response:133-23-19+1});

function rail(k){
 const w=[3,0,1,2,1,0,...Array(k).fill(3),1],n=w.length,a=Array.from({length:n+2},()=>0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i]|=1<<j;
 for(let i=0;i<n;i++)for(let b=0;b<2;b++)if(w[i]&(1<<b))a[n+b]|=1<<i;else a[i]|=1<<(n+b);
 a[n]|=1<<(n+1);
 return [H(select(a,range(n+2).filter(i=>i!==n))),H(a)];
}
for(const [k,h] of [[1,107],[2,181],[3,329],[6,2401]]){
 const got=rail(k);assert(String(got)===String([h,7*h]),"positive rail");
 console.log({k,got});
}
