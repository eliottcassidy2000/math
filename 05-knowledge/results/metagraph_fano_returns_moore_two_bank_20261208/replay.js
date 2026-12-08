'use strict';
const assert=require('node:assert/strict');
const L=[];for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++)if(b<(a^b))L.push([a-1,b-1,(a^b)-1]);const edges=[];const id=Array.from({length:7},()=>Array(7));for(let j=1;j<7;j++)for(let i=0;i<j;i++){id[i][j]=id[j][i]=edges.length;edges.push([i,j]);}const N=(1<<21)-1;
const arc=(T,i,j)=>i<j?T>>id[i][j]&1:1-(T>>id[i][j]&1);
function paths(T){let P=[];function f(p,b){if(b===127){P.push(p);return;}let u=p.at(-1);for(let j=0;j<7;j++)if(!(b>>j&1)&&(u===undefined||arc(T,u,j)))f([...p,j],b|1<<j);}f([],0);return P;}
function capsets(){const m=new Map();function f(p,b){if(b===127){const S=L.map(l=>l.map(i=>p[i]).sort((a,b)=>a-b)).sort((a,b)=>a.join().localeCompare(b.join()));m.set(S.map(x=>x.join()).join('|'),S);return;}for(let j=0;j<7;j++)if(!(b>>j&1))f([...p,j],b|1<<j);}f([],0);return [...m.values()];}
function cyclic(T,[a,b,c]){const q=arc(T,a,b);return q===arc(T,b,c)&&q===arc(T,c,a);}
function Fano(w){let T=0;for(let j=0;j<7;j++){let[a,b,c]=L[j];for(let[x,y]of [[a,b],[b,c],[c,a]])if(Number(x<y)===((w>>j)&1))T|=1<<id[x][y];}return T;}
function stats(){const C=capsets(),mem=new Map(),tab={};for(let w=0;w<128;w++){let T=Fano(w),P=paths(T);for(const p of P){let M=0;for(let j=0;j<6;j++)M|=1<<id[p[j]][p[j+1]];
const U=T^N^M;let V=mem.get(U);if(!V){V=[paths(U).length,C.filter(S=>S.every(l=>cyclic(U,l))).length];mem.set(U,V);}
let blue=true;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(arc(T,p[i],p[j])!==arc(T,p[6-j],p[6-i]))blue=false;
const alive=L.filter(l=>cyclic(U,l)).length;const K=P.length+','+V[0]+','+V[1]+','+Number(blue)+','+alive; tab[K]=(tab[K]||0)+1;}}
return {tab,capsets:C.length};}
function move(T,p){let M=0;for(let j=0;j<6;j++)M|=1<<id[p[j]][p[j+1]];return T^N^M;}
function two(){
 const C=capsets(), cache=new Map(), stats={},dstdiff = new Set();
 function data(U){if(!cache.has(U)){const P=paths(U);cache.set(U,[P.length,C.some(l=>l.every(t=>cyclic(U,t))),P]);}return cache.get(U);}
 for(let w=0;w<128;w++){
 const T=Fano(w), [h,,P]=data(T);
 for(const p of P){const S=move(T,p);for(const r of data(S)[2]){
 if(r[0]!==p[0]||r[6]!==p[6])continue;
 const U=move(S,r);if(U===T)continue;
 const [h2,F]=data(U);const same=L.every(t=>cyclic(U,t));
 const key=[h,h2,+F,+same].join();stats[key]=(stats[key]||0)+1;
 if(h!==h2&&F)dstdiff.add([w,h,h2].join());
 }}
 }return [stats,[...dstdiff].slice(0,20)];}

const P=capsets(),over={};
assert.equal(P.length,30);
for(let w=0;w<128;w++){
const T=Fano(w), H=paths(T).length,C=P.filter(S=>S.every(l=>cyclic(T,l)));
assert.equal(C.length,2);const n=C[0].filter(l=>C[1].some(m=>m.join()===l.join())).length;
assert.equal(n,H===171?3:0);over[H]=(over[H]||0)+1;
}
assert.deepEqual(over,{171:112,189:16});
const {tab}=stats();let B={};
for(let[k,v]of Object.entries(tab)){let[h,,c,b]=k.split(',');assert.equal(c,'0');const key=h+','+b;B[key]=(B[key]||0)+v;}
assert.deepEqual(B,{'171,0':16128,'171,1':3024,'189,0':2016,'189,1':1008});
const [R]=two();assert.equal(R['171,189,1,1'],2016);assert.equal(R['189,171,1,1'],2016);
assert.equal(R['171,175,0,0'],31248);assert.equal(R['189,175,0,0'],5376);
let T=Fano(0),p=[0,2,5,4,1,6,3],s=[0,1,2,5,4,6,3];
assert(paths(T).some(x=>x.join()===p.join()));
const U=move(T,p);assert(paths(U).some(x=>x.join()===s.join())); const V=move(U,s);
assert.equal(T,235586);assert.equal(U,1652543);assert.equal(V,694469);
assert.equal(paths(T).length,171);assert.equal(paths(V).length,189);assert(L.every(l=>cyclic(V,l)));
const G=Array.from({length:50},()=>new Set());function e(a,b){G[a].add(b);G[b].add(a);}
for(let x=0;x<5;x++)for(let y=0;y<5;y++){e(5*x+y,5*x+(y+1)%5);e(25+5*x+y,25+5*x+(y+2)%5);
for(let m=0;m<5;m++)e(5*x+y,25+5*m+((y-m*x)%5+5)%5);}
for(let i=0;i<50;i++){assert.equal(G[i].size,7);for(let j=i+1;j<50;j++)assert.equal([...G[i]].filter(x=>G[j].has(x)).length,G[i].has(j)?0:1);}
console.log('Fano overlap, all marked returns, and the exact Hoffman–Singleton two-bank chart verified.');
