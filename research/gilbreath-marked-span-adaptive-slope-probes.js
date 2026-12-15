'use strict';
console.log((()=>{
const U=[1,7,11,13,17,19,23,29],T=[[25,25,25,29,25],[38,38,117,38,38],[31,53,31,117,31]];
const rows=Array.from({length:15},(_,s)=>U.map(u=>T[s*u%3][s*u**3%5])),alpha=[25,29,31,38,53,117],bucket=rows.map(r=>[...new Set(alpha.map(a=>r.reduce((v,b,i)=>v|((a===b)<<i),0)))]);
function calc(E,H){
 const memo=new Map(),root=[];
 function go(a,h,U,k,ret=false){
  let union=a.reduce((x,y)=>x|y,0);if((union&(union-1))===0)return true;
  if(k===0||U===0)return false;
  const key=[a.join(),h,U,k].join("|");if(!ret&&memo.has(key))return memo.get(key);
  for(let p=1;p<15;p++)if(U>>p&1){
   let V=U^(1<<p),ok=true;
   if(h&&!go(a,h-1,V,k-1))continue;
   const out=[];
   for(const m of bucket[p]){let b=a.map((v,i)=>(v&m)|(i?a[i-1]&~m:0));if(!b.some(Boolean))continue;out.push(b)}
   out.sort((a,b)=>nBits(b.reduce((x,y)=>x|y,0))-nBits(a.reduce((x,y)=>x|y,0)));
   for(const b of out)if(!go(b,h,V,k-1)){ok=false;break}
   if(ok){if(ret)root.push(p);else{memo.set(key,true);return true}}
  }
  memo.set(key,ret?root.length>0:false);return ret?root.length>0:false;
 }
 const start=[255,...Array(E).fill(0)];let k=0;for(;k<=12;k++)if(go(start,H,32766,k))break;go(start,H,32766,k,true);return {E,H,k,root,n:memo.size};
}
const nBits=x=>{let k=0;while(x){x&=x-1;k++}return k};
const out=[[0,0],[0,1],[1,0],[0,2],[1,1],[2,0],[1,2]].map(([e,h])=>calc(e,h));if(out.map(o=>o.k).join()!=='2,3,4,5,6,7,8')throw Error('minimax');return out;

})());
