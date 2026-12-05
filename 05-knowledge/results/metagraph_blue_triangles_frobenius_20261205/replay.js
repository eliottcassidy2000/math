// node replay.js
const assert=require('node:assert/strict');

function edges(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e}
function table(n,mask,ee=edges(n)){
 const o=new Uint32Array(n),m=1<<n;for(let k=0;k<ee.length;k++){const [i,j]=ee[k];if(mask>>k&1)o[j]|=1<<i;else o[i]|=1<<j}
 const E=new Uint32Array(m*n),F=new Uint32Array(m*n),H=new Uint32Array(m);H[0]=1;
 for(let i=0;i<n;i++){E[(1<<i)*n+i]=1;F[(1<<i)*n+i]=1}
 for(let u=1;u<m;u++)for(let i=0;i<n;i++)if(u>>i&1){
 const e=E[u*n+i],f=F[u*n+i];H[u]+=e;
 for(let j=0;j<n;j++)if(!(u>>j&1)){let k=(u|1<<j)*n+j;if(o[i]>>j&1) E[k]+=e;else F[k]+=f}
 }
 return {E,F,H}
}

function canon(n,m,ee=edges(n)){
 const A=Array.from({length:n},()=>Array(n).fill(0));let deg=Array(n).fill(0);
 for(let j=0;j<ee.length;j++){let [x,y]=ee[j];if(m>>j&1)[x,y]=[y,x];A[x][y]=1;deg[x]++}
 const bags=Array.from({length:n},()=>[]);deg.forEach((v,i)=>bags[v].push(i));let mn=Infinity;
 function all(i,o){if(i===n){let c=0;ee.forEach(([x,y],j)=>{if(A[o[y]][o[x]])c|=1<<j});mn=Math.min(mn,c);return}
  for(const x of bags[i])if(!o.includes(x))all(i,[...o,x]);
  if(!bags[i].some(x=>!o.includes(x)))all(i+1,o)
 }all(0,[]);return mn;
}
function sq(n){if(n<2n)return n; let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)); for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const L=n=>(sq(5n*n*n)-n)/2n;
function V(n){let d=(1n+L(n+1n)-L(n+2n))&1n,q=(n+L(n+1n))&1n;return Number((q<<2n)|(((n+d)&1n)<<1n)|((q+d)&1n))}

function framedSymmetry(n){
 const ee=edges(n), mir=ee.map(([i,j])=>ee.findIndex(([p,q])=>p===n-1-j&&q===n-1-i));
 const orbits=ee.flatMap(([i,j],a)=>j-i>1&&mir[a]>=a?[(1<<a)|(1<<mir[a])]:[]);
 const grouped=new Map;
 for(let b=0;b<1<<orbits.length;b++){
  let m=0;orbits.forEach((v,i)=>{if(b>>i&1)m|=v;});
  const c=canon(n,m,ee),entry=grouped.get(c)??{m,b:0};entry.b++;grouped.set(c,entry);
 }
 return [...grouped.values()].map(({m,b})=>{
  const o=Array(n).fill(0);ee.forEach(([i,j],k)=>{if(m>>k&1)[i,j]=[j,i];o[i]|=1<<j;});
  const mask=(1<<n)-1,P=new Set;
  function go(p,S){
   if(S===mask){let u=0;ee.forEach(([i,j],k)=>{if(o[p[j]]>>p[i]&1)u|=1<<k;});P.add(u);return;}
   for(let a=(p.length?o[p.at(-1)]:mask)&~S;a;a&=a-1){
    const i=31-Math.clz32(a&-a);go([...p,i],S|1<<i);
   }
  }
  go([],0);return {m,b,s:P.size};
 });
}
for(let n=4;n<=8;n++){
 const a=framedSymmetry(n);
 assert(a.every(x=>7*x.b!==3*x.s));
 const edge=1<<edges(n).findIndex(([i,j])=>i===0&&j===n-1);
 const x=a.find(x=>canon(n,x.m)===canon(n,edge));
 assert.equal(x.s,1+2**(n-2));
 assert.equal(x.b,n%2?1:1+2**((n-2)/2));
}
const patt=new Set;
for(let m=1n;m<10000n;m++){const u=2n*m+1n,v=2n*m*(m+1n);patt.add([V(u),V(v),V(v+1n)].join('/'));}
assert.equal(patt.size,24);
console.log('Fermat reflection counts and all 24 ABC patterns verified on the stated finite replays.');
