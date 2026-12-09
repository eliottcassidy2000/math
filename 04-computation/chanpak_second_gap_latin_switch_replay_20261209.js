'use strict';

function ok(x){if(!x)throw Error("certificate failed");}
function V(n){return Array.from({length:n},(_,i)=>i);}
function perm(a){return !a.length?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(q=>[x,...q]));}
function pans(a,k){if(k===0)return [[]];return a.flatMap((x,i)=>pans(a.filter((_,j)=>j!==i),k-1).map(q=>[x,...q]));}
const p5=perm(V(5));const pairs=V(5).flatMap(i=>V(5).slice(i+1).map(j=>[i,j]));
function rows(n,z){
 const A=V(n).map(()=>0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++){
  if((z>>k)&1)A[i]|=1<<j;else A[j]|=1<<i;
 }return A;
}
const E=(R,i,j)=>Boolean(R[i]&(1<<j));
function strong(R){const S=new Set([0]),Q=[0];for(const x of Q)for(let j=0;j<R.length;j++)if(E(R,x,j)&&!S.has(j)){S.add(j);Q.push(j);}
 if(S.size!==R.length)return false;
 const T=new Set([0]),W=[0];for(const x of W)for(let j=0;j<R.length;j++)if(E(R,j,x)&&!T.has(j)){T.add(j);W.push(j);}
 return T.size===R.length;
}
function good(R,p){return p.every((x,i)=>!i||E(R,p[i-1],x));}
function paths(R,U=V(R.length)){return perm(U).filter(p=>good(R,p)).length;}
function A(R){
 const M=V(R.length).map(()=>V(R.length).map(()=>0));for(const k of [2,4])for(const p of pans(V(R.length),k))if(good(R,p)){
  const U=V(R.length).filter(x=>!p.includes(x));M[p[0]][p.at(-1)]+=paths(R,U);
 }return M;
}
function attach(R,x){const n=R.length;return [...R.map((a,i)=>a+(((x>>i)&1)<<n)),((1<<n)-1)^x];}
function spec(R,M){
 const H=paths(R),A={};
 for(let x=0;x<2**R.length;x++){
  const Z=attach(R,x);if(!strong(Z))continue;
  const cost=M.reduce((s,r,i)=>s+(((x>>i)&1)?0:r.reduce((u,z,j)=>u+z*((x>>j)&1),0)),0);
  ok(H+2*cost===paths(Z));
  A[cost]=A[cost]??[];A[cost].push(x);
 }
 return {H,A};
}
function canon(R){return Math.min(...p5.map(q=>pairs.reduce((s,[i,j],k)=>s+(Number(E(R,q[i],q[j]))<<k),0)));}

const masks=[0,1,3,5,7,11,15,31];
const table=masks.map(mask=>{
 const R=V(5).map(i=>1<<((i+1)%5));
 for(let i=0;i<5;i++){const j=(i+2)%5;if((mask>>i)&1) R[i]|=1<<j;else R[j]|=1<<i;}
 const M=A(R),{H,A: costs}=spec(R,M);
 return {mask,H,R,costs:Object.keys(costs).map(Number)};
});
function hDP(R){
 const n=R.length, Q=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)Q[1<<i][i]=1;
 for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(Q[m][i])for(let j=0;j<n;j++)if(!(m&(1<<j))&&E(R,i,j))Q[m|(1<<j)][j]+=Q[m][i];
 return Q.at(-1).reduce((s,x)=>s+x,0);
}
function tail(R,v,k){
 const n=R.length,R2=R.map((r,i)=>i===v?r:r|(((1<<k)-1)<<n));
 for(let j=0;j<k;j++)R2.push((1<<v)|(((1<<k)-1)^((1<<(j+1))-1))<<n);
 return hDP(R2);
}
function port(R,v,h){
 const a=tail(R,v,1),b=tail(R,v,2),x=(b-a)/2;return [x,x-(a-h)];
}
const anc=[40,1,3,6,15,30],one=[56,1,3,6,14,30],two=[40,9,3,4,15,30];
const cache=new Map(),get=(R,v,h)=>{let k=R.join(",")+":"+v;if(!cache.has(k))cache.set(k,port(R,v,h));return cache.get(k);};

const latin={};
for(let z=0;z<512;z++){
 const C=V(3).map(i=>V(3).map(j=>(z>>(3*i+j))&1));
 const R=V(6).map(i=>1<<((i+1)%3+3*Math.floor(i/3)));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(C[i][j]) R[i]|=1<<(3+j);else R[3+j]|=1<<i;
 let cut=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(C[i][j])
   for(const [x,y] of [[0,1],[-1,0],[1,1],[-1,-1]])if(!C[(i+x+3)%3][(j+y+3)%3])cut++;
 const H=hDP(R);
 ok(H>=9+2*cut);
 ok((z===0||z===511)?H===9:H===17||H>=23);
 latin[H]=(latin[H]??0)+1;
}
function pack(R,k){
 const C=pans(V(R.length),k).filter(p=>p[0]===Math.min(...p)&&good(R,p)&&E(R,p.at(-1),p[0]));
 return C;
}
function ledger(R) {
 const C=pack(R,3),P=pack(R,5);
 return [C.length,P.length,C.reduce((s,r,i)=>s+C.slice(i+1).filter(q=>r.every(x=>!q.includes(x))).length,0)];
}
ok(JSON.stringify([anc,one,two].map(ledger))==="[[5,4,0],[6,5,0],[5,4,1]]");
ok(JSON.stringify([anc,one,two].map(hDP))==="[19,23,23]");
for(const x of table)ok(!x.costs.includes((21-x.H)/2));
const seed=[26,60,57,48,32,1],seed2=[18,52,57,51,32,1];
ok(hDP(seed)===15&&hDP(seed2)===17&&port(seed,5,15).join()==="12,0"&&port(seed2,5,17).join()==="12,0");
for(let k=1;k<=4;k++)ok(tail(seed,5,k)===12*2**k+3&&tail(seed2,5,k)===12*2**k+5);
const book=[];
let stable=[{ways:1n,B:0n}];
for(let J=1;J<=85;J++){
 const n=[],term=[];
 for(let i=0;i<stable.length;i++)if(stable[i])for(const b of [0,1]){
  const o=i+b,B=b===1?3n*stable[i].B+2n**BigInt(J-1):stable[i].B;
  const v=2n*3n**BigInt(o)<2n**BigInt(J)?term:n;
  v[o]??={ways:0n,B:0n};v[o].ways+=stable[i].ways;if(v[o].B<B)v[o].B=B;
 }
 stable=n;
 const o=term.findIndex(Boolean);
 if(o>=0){
  const posts=term.filter(Boolean);ok(posts.length===1);
  let A=0n;
  for(let k=1;k<=o;k++){
   let i=1;
   while(3n**BigInt(k-1)>=2n**BigInt(i))i++;
   A+=3n**BigInt(o-k)*2n**BigInt(i);
  }
  ok(A===term[o].B);
  if(J===65)book.push({J,o,B:String(A),terminal:String(term[o].ways),surviving:String(n.reduce((s,x)=>s+(x?.ways??0n),0n))});
 }
}
const result={table:table.map(({mask,H,costs})=>({mask,H,costs})),latin,ledgers:[anc,one,two].map(ledger),seed:[seed,seed2],book};

const fixed=Array.from({length:7},()=>Array(7).fill(null));
for(const c of [[0,1,2],[0,1,3],[3,4,5],[4,5,6]])for(let i=0;i<3;i++){
 const a=c[i],b=c[(i+1)%3];ok(fixed[a][b]!==false);fixed[a][b]=true;fixed[b][a]=false;
}
const fixedRows=fixed.map(r=>r.reduce((s,e,i)=>s+(e?1<<i:0),0));
const free=V(7).flatMap(a=>V(7).slice(a+1).filter(b=>fixed[a][b]===null).map(b=>[a,b]));
ok(free.length===11);let P4min=Infinity;
for(let z=0;z<1<<free.length;z++){
 const R=[...fixedRows];free.forEach(([a,b],i)=>{if((z>>i)&1)R[a]|=1<<b;else R[b]|=1<<a;});
 P4min=Math.min(P4min,hDP(R));
}
ok(P4min===31&&hDP([114,124,121,81,32,72,16])===31);result.P4min=P4min;
if(typeof console!=="undefined")console.log(JSON.stringify(result,null,2));
