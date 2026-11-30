const assert=require('node:assert/strict');
function build(n,arcs){
const C=Array(n).fill(0n);for(let [i,j] of arcs)C[i]|=1n<<BigInt(j);
for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(C[i]>>BigInt(k)&1n)C[i]|=C[k];
const B=Array(n).fill(0n);
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(C[i]>>BigInt(j)&1n)B[j]|=1n<<BigInt(i);
const pop=x=>{let y=0;while(x){x&=x-1n;y++;}return y};
const U=C.map(pop),L=B.map(pop), choose2=x=>x*(x-1)/2;const k=-U.reduce((a,u,i)=>a+u+choose2(u)+choose2(L[i])-u*L[i],0);return {n,C,B,w:U.map((v,i)=>v-L[i]),k};
}
function bad({n,C},L){let z=0;const R=(a,b)=>C[a]>>BigInt(b)&1n;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)if(R(L[a],L[c])&&!R(L[a],L[b])&&!R(L[b],L[c]))z++;
return z;}
function all(P){const L=[],res=[];let F=(1n<<BigInt(P.n))-1n;
function visit(I){if(I===F){res.push(L.slice());return;}
for(let i=0;i<P.n;i++){let b=1n<<BigInt(i);if(I&b||P.B[i]&~I)continue;L.push(i);visit(I|b);L.pop();}}
visit(0n);return res}
function dp(P){const T=new Map(),full=(1n<<BigInt(P.n))-1n;
function f(S,j){if(S===full)return [0,1n];
if(T.has(S))return T.get(S);let best=-Infinity,count=0n;
for(let i=0;i<P.n;i++){const b=1n<<BigInt(i);if(S&b||P.B[i]&~S)continue;let [z,q]=f(S|b,j+1);z+=j*P.w[i];if(z>best){best=z;count=q;}else if(z===best)count+=q;}
T.set(S,[best,count]);return [best,count];}
let [best,count]=f(0n,0);return {best,count,states:T.size+1};}
let checked=0,moves=0;
for(let n=1;n<=5;n++){
const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
for(let k=0;k<2**A.length;k++){
 const P=build(n,A.filter((_,i)=>k>>i&1)),L=all(P), h=dp(P);
 const b=L.map(x=>bad(P,x)),z=L.map(x=>x.reduce((c,v,i)=>c+i*P.w[v],0)),K=P.k; assert.equal(K,b[0]+z[0]);
 assert.equal(h.best,Math.max(...z));assert.equal(h.count,BigInt(z.filter(t=>t===h.best).length));
 for(let i=0;i<L.length;i++){assert.equal(K,b[i]+z[i]);checked++;
  for(let j=0;j<n-1;j++){let a=L[i][j],c=L[i][j+1];
   if(P.C[a]>>BigInt(c)&1n)continue;
   const W=L[i].slice();[W[j],W[j+1]]=[c,a];
   assert.equal(bad(P,W)-b[i],P.w[c]-P.w[a]);moves++;
  }
 }
}}
const X=build(7,Array.from({length:6},(_,k)=>[k%3,3+((k%3+(k<3?1:2))%3)]));
const W=all(X), b=W.map(l=>bad(X,l));
assert(Math.min(...b)>0); console.log("n=7 standard example + isolated site",W.length,Math.min(...b),Math.max(...b));
function bridge(n){const A=[],s=n>>1;for(let i=0;i<n-1;i++)if(i!==s-1)A.push([i,i+1]);A.push([Math.floor(s/2),s+Math.floor((n-s)/2)]);return build(n,A);}
for(let n of [6,8,12,20,40,64]){
 const P=bridge(n),h=dp(P),L=Array.from({length:n},(_,i)=>i);
 const v=bad(P,L)+L.reduce((c,x,i)=>c+i*P.w[x],0);
 console.log("bridged chains n/states/min defects/optimal extensions",n,h.states,v-h.best,String(h.count));
}
console.log("exact checks extensions/swaps",checked,moves);
