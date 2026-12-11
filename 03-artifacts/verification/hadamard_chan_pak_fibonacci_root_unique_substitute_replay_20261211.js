const assert=require('node:assert/strict');
const B=[[3,5,6,8,9],[0,4,5,6,8,9],[0,1,3,6],[1,4],[0,2,5,6,7,8,9],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7,9],[7,5,2,6,3]];
const base=B.map(a=>a.reduce((m,i)=>m|1<<i,0));
function full(U,C){const b=base.slice(), g=740;for(let i=0;i<U.length;i++){let k=10+i, a=g|8|256|((C>>i&1)?0:3);for(let j=0;j<10;j++)if(!(a>>j&1))b[j]|=1<<k;b.push(a|(U[i]<<10));}return b;}
function count(b,S=(1<<b.length)-1){const n=b.length,d=new Float64Array(n*(S+1));for(let i=0;i<n;i++)if(S>>i&1)d[(1<<i)*n+i]=1;
for(let s=1;s<S;s++)if(!(s&~S))for(let v=0;v<n;v++){const x=d[s*n+v];if(!x)continue;let t=b[v]&~s&S;while(t){let z=t&-t;t^=z;d[(s|z)*n+31-Math.clz32(z)]+=x;}}return d.subarray(S*n).reduce((a,v)=>a+v,0);}
function root(U,C){const rev=U.map((_,i)=>U.reduce((b,mask,j)=>b|((mask>>i&1)<<j),0));const n=U.length,lim=1<<n,d=new Float64Array(n*lim);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<lim;s++)for(let v=0;v<n;v++)if(d[s*n+v]){let t=rev[v]&~s;while(t){const z=t&-t;t^=z;d[(s|z)*n+31-Math.clz32(z)]+=d[s*n+v];}}return d.subarray((lim-1)*n).reduce((m,x,i)=>m+((C>>i&1)?x:0),0);}

function* boards(n,canonical){
 const fixed=Array(n).fill(0),pairs=[];
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
   if(canonical&&y===x+1)fixed[x]|=1<<y;else pairs.push([x,y]);
 }
 for(let bits=0;bits<1<<pairs.length;bits++){
   const u=fixed.slice();pairs.forEach(([x,y],j)=>{if(bits>>j&1)u[x]|=1<<y;else u[y]|=1<<x;});yield u;
 }
}
function reachesFirst(U){
 let m=1<<(U.length-1),old;
 do{old=m;for(let j=0;j<U.length;j++)if(m>>j&1)m|=U[j];}while(old!==m);
 return !!(m&1);
}
const rootCounts=[];
for(let n=3;n<=7;n++){
 let z=0;for(const U of boards(n,true))if(reachesFirst(U)&&root(U,1)===1)z++;
 rootCounts.push(z);
}
assert.equal(rootCounts.join(','),'1,3,8,21,55');
const cap=globalThis.cap??4;let checks=0;
for(let n=1;n<=cap;n++)for(const U of boards(n,false))for(let C=0;C<1<<n;C++){
 const b=full(U,C),lo=count(b);b[0]|=2;b[1]&=~1;
 assert.equal(count(b)-lo,2*root(U,C));checks++;
}
console.log({rootCounts,checks});