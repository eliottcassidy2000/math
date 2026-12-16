# The last norm-120 tetrahedron has five possible target mixtures in the integer quotient

In the [one-tetrahedron setting](https://github.com/eliottcassidy2000/math/blob/7a273ae5ae0b79db12c7fafb7a9d2f9da3761b10/research/moore57-norm120-unique-k4-component-cover-packet.md), mark the unique size-four component on the first shore. At the integer component-quotient level, its touched target components have exactly these possibilities:
```
32;   8+24;   16+16;   8+12+12;   4+28.
```
In particular the only mixture supported entirely on sizes 8, 12 and 16 is either two size-16 covers, or the 8+12+12 combination. The first possibility gives one cover on *each* size-16 component; it is not a demand for two distinct covers on a single component.

The [component census](https://github.com/eliottcassidy2000/math/blob/d79a00d5630012ba93216a37daaa4bfb67f955c8/research/moore57-norm120-four-five-tetrahedra-excluded.md) gives 20 candidate size pairs after the individual row tests. For every target subset summing to 32 in which each order is divisible by four, force row k_j=b_j/4 on the named targets and zero elsewhere. Then check all reciprocal column degrees and the scaled Gram on the component-constant space. Fourteen size pairs succeed; exactly one permits two distinct marked target mixtures (8+24 and 8+12+12). Every listed mixture thus has a quotient witness, not a certified binary incidence chart.

When the mixture is 32, the off-diagonal quotient identity forces every other source row to have degree exactly four into that target. At the binary level, each outside source vertex must select one vertex in each of the four cover fibers: it shares exactly one neighbor with each vertex of the tetrahedron and there are no other target components available for that common neighbor. This is an actual marked incidence constraint rather than another summed norm.

```js
function run(K){
 const P=[];function part(s,m,a){if(!s){P.push(a);return}for(let j=m;j<=s;j+=2)part(s-j,j,[...a,j]);}part(60,4,[]);
 const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b,c=a=>a.filter(x=>x===4).length;
 const cache=new Map();
 function rows(a,B){const key=a+":"+B.join();if(cache.has(key))return cache.get(key);const D=B.reduce(lcm,a),T=D+4*D/a,out=[];
 function go(i,tot,z,w){if(i===B.length){if(tot===8&&z===T)out.push(w);return;}const b=B[i],g=gcd(a,b),step=b/g;
 for(let k=0;tot+k<=8&&z+D/b*k*k<=T;k+=step){if((b===4&&k>1)||(a===4&&a*k/b>1))break;
 if(i&&B[i-1]===b&&w[i-1]<k)break;
 go(i+1,tot+k,z+D/b*k*k,[...w,k]);}}
 go(0,0,0,[]);cache.set(key,out);return out;
 }
 const out=[];let ct=[0,0,0];for(const A of P){if(c(A)!==K)continue;for(const B of P){if(A.length!==B.length||c(B)>K||Math.max(...A)*(1+c(B))>64||Math.max(...B)*(1+c(A))>64)continue; ct[0]++;
 if(!A.every(a=>rows(a,B).length)||!B.every(b=>rows(b,A).length))continue;ct[1]++;out.push({A,B});}}
 return {P:P.length,ct,out};
}
function solve(A,B,pattern){
 const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b,D=[...A,...B].reduce(lcm,1);
 let W=[],load=Array(B.length).fill(0),nodes=0,sol=null;
 function go(i){nodes++;if(i===A.length){sol=W.map(w=>w.slice());return true;}
 const a=A[i],target=D+4*D/a;
 function row(j,d,z,p,w){if(j===B.length){if(d!==8||z!==target||p.some(t=>t!==D))return false;
 W.push(w.slice());for(let k=0;k<B.length;k++)load[k]+=a*w[k]/B[k];let ok=go(i+1);if(ok)return true;W.pop();for(let k=0;k<B.length;k++)load[k]-=a*w[k]/B[k];return false;}
 const b=B[j],step=b/gcd(a,b);
 let mx=Math.min(8-d,Math.floor((8-load[j])*b/a),b===4?1:8,a===4?Math.floor(b/a):8);
 if(j&&B[j-1]===b&&W.every(t=>t[j]===t[j-1]))mx=Math.min(mx,w[j-1]);
 for(let k=0;k<=mx&&z+D/b*k*k<=target;k+=step){if(i===A.length-1&&load[j]+a*k/b!==8)continue;
 if(i===0&&k!==pattern[j])continue;let q=p.map((v,h)=>v+D/b*k*W[h][j]);if(q.some(v=>v>D))continue;
 w.push(k);if(row(j+1,d+k,z+D/b*k*k,q,w))return true;w.pop();}
 return false;
 }return row(0,0,0,Array(i).fill(0),[]);
 }
 go(0);return {nodes,sol};
}
let count=0, hist={};
for(const {A,B} of run(1).out){
 const by=new Set();
 function visit(j,left,p){
  if(!left){
   const w=p.concat(Array(B.length-j).fill(0));
   if(solve(A,B,w).sol)by.add(B.filter((_,k)=>w[k]).join(","));
   return;
  }
  if(j===B.length)return;
  for(const a of [1,0]){
   if(a&&(B[j]%4||B[j]>left))continue;
   visit(j+1,left-a*B[j],[...p,a*B[j]/4]);
  }
 }
 visit(0,32,[]);
 if(by.size)count++;
 for(const k of by)hist[k]=(hist[k]??0)+1;
}
if(count!==14||JSON.stringify(hist)!=='{"32":6,"8,24":3,"16,16":3,"8,12,12":1,"4,28":2}')throw Error("count");
```
