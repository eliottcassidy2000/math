'use strict';
const assert=require('node:assert/strict');
function census(n,stop){
 const adj=Array(n).fill(0),free=[];
 const arc=(i,j)=>adj[i]|=1<<j;
 for(let i=0;i<n;i++)arc(i,(i+1)%n);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!((adj[i]>>j&1)||(adj[j]>>i&1)))free.push([i,j]);
 const base=adj.slice(),cnt=new Map(),example=new Map(),F=(1<<n)-1;
 for(let mask=0;mask<(1<<free.length);mask++){
  for(let i=0;i<n;i++)adj[i]=base[i];
  for(let i=0;i<free.length;i++){let [a,b]=free[i];if(mask>>i&1)arc(a,b);else arc(b,a);}
  const ar=new Int32Array((1<<n)*n);
  for(let i=0;i<n;i++)ar[(1<<i)*n+i]=1;
  for(let s=1;s<F;s++)for(let i=0;i<n;i++)if(ar[s*n+i]){
    for(let k=adj[i]&~s;k;k&=k-1){let b=k&-k,j=31-Math.clz32(b);ar[(s|b)*n+j]+=ar[s*n+i];}
  }
  let H=0;for(let i=0;i<n;i++)H+=ar[F*n+i];
  if(H===stop)return {mask,rows:adj.slice()};
  cnt.set(H,1+(cnt.get(H)||0));if(!example.has(H))example.set(H,{mask,rows:adj.slice()});
 }
 return {vals:[...cnt.keys()].sort((a,b)=>a-b),counts:cnt,example,free};
}
for(let n=3;n<=7;n++){
 const c=census(n); console.log(n,c.vals.length,c.vals[0],c.vals.at(-1),c.counts.get(c.vals[0]));
 if(n<=6)console.log(c.vals.join(', '));
 if(n===7){
  assert.equal(c.vals[0],25);assert(!c.example.has(63));

 } else assert(!c.counts.has(7)&&!c.counts.has(21));
}

function count(A,cycle=false){
 const n=A.length,F=(1<<n)-1, ar=new Int32Array((1<<n)*n);
 for(let i=0;i<n;i++)if(!cycle||i===0)ar[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++)for(let i=0;i<n;i++)if(ar[s*n+i])
  for(let k=A[i]&~s;k;k&=k-1){let b=k&-k,j=31-Math.clz32(b);ar[(s|b)*n+j]+=ar[s*n+i];}
 return A.reduce((z,row,i)=>z+(!cycle||(row&1)?ar[F*n+i]:0),0);
}
function iso(A,B){
 let p=[];
 function f(){if(p.length===A.length)return true;
  let i=p.length;for(let v=0;v<B.length;v++)if(!p.includes(v)&&p.every((w,j)=>(A[j]>>i&1)===(B[w]>>v&1))){
   p.push(v);if(f())return true;p.pop();
  }return false;
 }return f();
}
const a=[102,252,248,241,225,192,128,1],b=[50,252,249,241,224,192,129,1];
const converse=A=>A.map((_,i)=>A.reduce((s,row,j)=>s|((row>>i&1)<<j),0));
assert(iso(converse(a),b)&&!iso(a,b));
for(const A of [a,b]){
 assert.equal(count(A),63);assert.equal(count(A,true),1);
 let equals=0,down=0;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
  let B=A.slice();B[i]^=1<<j;B[j]^=1<<i;
  const h=count(B);
  assert(h!==65);if(h===61)++down;if(h===63){++equals;assert(iso(A,B));}
 }
 assert.equal(down,1);assert.equal(equals,3);
}
console.log('Both 63 classes have one exit to 61 and none to 65.');
