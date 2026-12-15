'use strict';

function mul(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&4)x^=7;}return z;}
const G=[[1,0],[1,1],[1,2],[1,3],[0,1]],T=[0,1,2],Q=[];
for(let t of T)for(let [a,b] of G){
 const Z=[0n,0n,0n,0n];
 for(let x=0;x<256;x++){const d=x&3,e=x>>2&3,u=x>>4&3,v=x>>6&3;
  const z=mul(a,d^mul(t,u))^mul(b,e^mul(t,v));Z[z]|=1n<<BigInt(x);}
 Q.push(Z);
}
const U=(1n<<256n)-1n,Y=(1n<<16n)-1n;
const state=new Map;let count=0;
function go(k,a,b,used){
 const c=a|b;if(!(c&Y)||!(c&(U^Y)))return true;if(!k)return false;
 const key=used+','+k+','+a.toString(16)+','+b.toString(16);if(state.has(key))return state.get(key);
 count++; let options=Q.map((Z,i)=>[i,Z.map(p=>[a&p,(a&(U^p))|(b&p)])]).filter(([i])=>!(used>>i&1));
 function pc(y){let n=0;for(;y;y&=y-1n)n++;return n;}
 if(k>=3)options.sort(([,v],[,w])=>Math.max(...v.map(([a,b])=>pc(a|b)))-Math.max(...w.map(([a,b])=>pc(a|b))));
 const t=options.some(([i,V])=>V.every(([a,b])=>go(k-1,a,b,used|(1<<i))));state.set(key,t);return t;
}
const yes=Q[0].map(v=>go(5,v,U^v,1));

if(yes.some(x=>!x))throw Error('fresh six-read tree');
console.log(JSON.stringify({fresh:yes,count}));
