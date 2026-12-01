"use strict";
const assert=require("node:assert/strict");
function graph(n,f) {return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>a!==b&&!!f(a,b)));}
const C=graph(5,(a,b)=>[1,4].includes((a-b+5)%5));
const pairs=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) pairs.push([i,j]);
const P=graph(10,(a,b)=>pairs[a].every(i=>!pairs[b].includes(i)));
const mod5=x=>(x%5+5)%5;
const S=graph(50,(a,b)=>{
 if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5), j=Math.floor(b%25/5), x=a%5, y=b%5;
 if(a<25&&b>=25)return mod5(y-x-i*j)===0;
 return i===j&&[a<25?1:2,a<25?4:3].includes(mod5(y-x));
});

function pop(v){v-=v>>>1&0x55555555;v=(v&0x33333333)+(v>>>2&0x33333333);return Math.imul((v+(v>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
function rankBasis(vectors){const b=new Map;for(let v of vectors)while(v){const h=v.toString(2).length-1;if(!b.has(h)){b.set(h,v);break;}v^=b.get(h);}return [...b.values()];}
function enumerator(B,n){
 const L=B.map(v=>Number(v&0xffffffffn)),H=B.map(v=>Number(v>>32n)),small=Array(n+1).fill(0);
 let l=0,h=0;
 for(let a=0;a<2**B.length;a++){if(a){const k=31-Math.clz32(a&-a);l^=L[k];h^=H[k];}small[pop(l)+pop(h)]++;}
 return small.map(BigInt);
}
function dual(W){
 const n=W.length-1, sz=W.reduce((a,b)=>a+b,0n), K=[];
 for(let j=0;j<=n;j++){
  let a=1n,b=BigInt(n-2*j);K[j]=[a,b];
  for(let k=1;k<n;k++){const c=(BigInt(n-2*j)*b-BigInt(n-k+1)*a)/BigInt(k+1);K[j].push(c);a=b;b=c;}
 }
 return W.map((_,k)=>{const a=W.reduce((s,c,j)=>s+c*K[j][k],0n);assert.equal(a%sz,0n);return a/sz;});
}
for(const G of [P,S]){
 const n=G.length,d=G[0].filter(Boolean).length;
 const Basis=rankBasis(G.map(r=>r.reduce((s,e,i)=>e?s|(1n<<BigInt(i)):s,0n)));
 const D=enumerator(Basis,n),C=dual(D);
 assert.equal(D.findIndex((v,i)=>i>0&&v>0n),d);
 assert.equal(D[d],BigInt(n));
 console.log({d,imageRank:Basis.length,minimumWords:D[d].toString(),firstEvenWeight:D.findIndex((v,i)=>i>0&&i%2===0&&v>0n)});
 assert.equal(C.findIndex((c,i)=>i>0&&c>0n),d+1);
 console.log({n,d,kernel:n-Basis.length,minimum:d+1,minimumWords:C[d+1].toString()});
 const r=d===3?1:2,m=d-1;
 const heads=G[0].flatMap((u,i)=>u?[i]:[]);
 const L=heads.map(h=>G[h].flatMap((u,i)=>u&&i!==0?[i]:[]));
 const loc=L.flat(), N=loc.map(i=>loc.flatMap((j,k)=>G[i][j]?[k]:[]));
 for(let i=0;i<loc.length;i++)for(let j=0;j<loc.length;j++){
   const common=N[i].filter(k=>N[j].includes(k)).length;
   assert.equal(common+Number(G[loc[i]][loc[j]]),m*Number(i===j)+Number(Math.floor(i/m)!==Math.floor(j/m)));
 }
 const k=r+1,tally={};
 for(let bits=1;bits<1<<d;bits++)if(pop(bits)===k){
   const active=new Set(loc.flatMap((_,i)=>bits>>Math.floor(i/m)&1?[i]:[])),wanted=new Set(active),slices=[];
   while(active.size){
    const root=active.values().next().value, Q=[root];active.delete(root);
    for(let j=0;j<Q.length;j++)for(const u of N[Q[j]])if(active.delete(u))Q.push(u);
    const counts=heads.map((_,b)=>Q.filter(i=>Math.floor(i/m)===b).length).filter(x=>x>0),z=counts[0];
    assert.equal(counts.length,k);assert(counts.every(q=>q===z));assert.equal(k*z%m,0);
    const members=new Set(Q);
    for(let u=0;u<loc.length;u++)if(!wanted.has(u))assert.equal(N[u].filter(v=>members.has(v)).length,k*z/m);
    slices.push(z);
   }
   const key=slices.sort((a,b)=>a-b).join("+");tally[key]=(tally[key]||0)+1;
 }
 console.log({d,root:0,I:k,selectedComponentFibreWidths:tally});
}
assert.equal(27*55-1463,22);assert.equal(31*55-1672,33);
assert.equal(Math.ceil(48*56/52),52);
