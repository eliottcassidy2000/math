// node heisenberg_minimum_marked_charts_20261211.js
'use strict';
function test(p,r){
 const n=p**3,m=x=>((x%p)+p)%p,inv2=(p+1)/2,idx=(x,y,z)=>m(x)+p*m(y)+p*p*m(z);
 const G=Array.from({length:n},(_,i)=>[i%p,Math.floor(i/p)%p,Math.floor(i/(p*p))]);
 const dirs=G.filter(v=>v.find(x=>x)===1),inv=G.slice(0,p).map(([z])=>G.slice(0,p).findIndex(([i])=>i*z%p===1));
 function ranker(){
  const B=Array(n);let rank=0;
  function add(row){for(let i=0;i<n;i++)if(row[i]){
    if(B[i]){let f=row[i];for(let j=i;j<n;j++)row[j]=(row[j]+p*p-f*B[i][j])%p;}
    else {const c=inv[row[i]];for(let j=i;j<n;j++)row[j]=row[j]*c%p;B[i]=row;rank++;return;}
  }}
  return {add,get:()=>rank};
 }
 const mul=([x,y,z],[a,b,c])=>idx(x+a,y+b,z+c+(x*b-y*a)*inv2);
 function chart(v,func){const seen=new Set();for(const g of G){
  const i=idx(...g);if(seen.has(i))continue;
  const line=Array.from({length:p},(_,t)=>mul(g,v.map(x=>x*t)));line.forEach(x=>seen.add(x));
  for(let j=0;j<=r;j++)func(line,j);
 }}
 function row(line,j,w){
  const a=new Uint16Array(n);line.forEach((e,t)=>{const e2=w?mul(w,G[e]):e,c=(t**j)%p;
   a[e2]=(a[e2]+c)%p;if(w)a[e]=(a[e]+p-c)%p;});return a;
 }
 const diff=ranker(),selected=ranker();
 for(const v of dirs)chart(v,(l,j)=>{for(const w of [[1,0,0],[0,1,0]])diff.add(row(l,j,w));});
 const q=diff.get();
 for(const v of dirs){const atOrigin=Array.from({length:p},(_,t)=>idx(...v.map(x=>x*t)));diff.add(row(atOrigin,r));}
 const k=p-1-r,B=r===0?[...Array.from({length:p},(_,b)=>[1,b,0]),...Array.from({length:p-1},(_,b)=>[1,b,1])]:Array.from({length:k+1},(_,b)=>[1,b,0]);
 for(const v of B)chart(v,(l,j)=>selected.add(row(l,j)));
 const want=n-(k+2)*(k+1)*k/6;
 if(diff.get()!==want||selected.get()!==want||diff.get()-q!==B.length)throw Error([p,r,q,diff.get(),selected.get(),want,B.length]);
 return [p,r,want,B.length];
}
console.log([[3,0],[3,1],[3,2],[5,0],[5,1],[5,2],[5,4],[7,0]].map(([p,r])=>test(p,r)));
