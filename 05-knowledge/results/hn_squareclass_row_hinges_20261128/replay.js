
const ok=(x,m)=>{if(!x)throw Error(m)};
const eq=(a,b)=>String(a)===String(b);
function valuations(n,e,B,mask){
 const p=Array(n).fill(null),g=Array.from({length:n},()=>[]);
 e.forEach(([u,v,f,c,a],i)=>{
  const d=(mask>>i&1)?-a:a,r=Array(B).fill(0);r[0]=f;r[c]+=d;
  g[u].push([v,r]);g[v].push([u,r.map(x=>-x)]);
 });
 for(let u=0;u<n;u++)if(!p[u]){
  const q=[u];p[u]=Array(B).fill(0);
  for(let x of q)for(let [y,d] of g[x]){
   const a=p[x].map((v,i)=>v+d[i]);if(p[y]&&!eq(p[y],a))return null;
   if(!p[y]){p[y]=a;q.push(y);}
  }
 }
 return p;
}
function joint(n,e,B){for(let m=0;m<1<<e.length;m++)if(valuations(n,e,B,m))return true;return false;}
function split(n,e,B){
 for(let j=0;j<B;j++){
  const idx=e.flatMap((x,i)=>x[3]===j&&x[4]!==0?[i]:[]);
  const scalar=e.map(([u,v,f,c,a])=>[u,v,j===0?f:0,0,c===j?a:0]);
  let works=false;
  for(let m=0;m<1<<idx.length&&!works;m++){
   let M=0;for(let i=0;i<idx.length;i++)M|=(m>>i&1)<<idx[i];
   works=!!valuations(n,scalar,1,M);
  }if(!works)return false;
 }
 return true;
}
let seed=7239;
const rand=m=>{seed=(Math.imul(seed,1664525)+1013904223)|0;return (seed>>>0)%m;};
for(let s=0;s<5000;s++){
 const n=3+rand(3),e=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(rand(7)<4)e.push([u,v,rand(7)-3,rand(4),rand(4)]);
 ok(joint(n,e,4)===split(n,e,4),'joint vs split');
}
// First triangle: units measured in fifths, with basis 1,sqrt(6).
ok(!split(3,[[0,1,0,0,4],[0,2,0,0,3],[1,2,0,1,2]],2),'forced loop');
// Second triangle: units measured in halves, basis 1,sqrt(3).
ok(split(3,[[0,1,0,1,1],[1,2,0,1,1],[0,2,0,0,0]],2),'equilateral');
const rows=[0,14,9,4]; // heights in sixteenths
const gains=[[0,1,0,1,2],[1,2,0,2,1],[2,3,0,2,1]];
let canAdd=false;
for(let mask=0;mask<8;mask++){
 const q=valuations(4,gains,3,mask),D=q[3].map((v,i)=>v-q[0][i]);
 ok(Math.abs(D[1])===2,'sqrt(15) parity');
 canAdd ||= D[0]===0&&Math.abs(D[1])===4&&D[2]===0;
}
ok(!canAdd,'forbidden survives all signs');
ok(16**2-(rows[0]-rows[1])**2===2**2*15 && 16**2-(rows[1]-rows[2])**2===231 && 16**2-(rows[0]-rows[3])**2===4**2*15,'gains from real rows');
console.log('5,000 factorization controls, two triangles and one parity-pruned forbidden contact passed');
