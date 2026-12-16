# Six component-size signatures for the norm-120 single-32 class graph

In the [single-32 transversal packet](https://github.com/eliottcassidy2000/math/blob/f6c61f48e9f5314fa7088ea11d74569af0679318/research/moore57-norm120-single-32-transversal-equivalence.md), the 28 class vertices form the cubic graph R_* (two classes adjacent when disjoint). The [marked component quotient](https://github.com/eliottcassidy2000/math/blob/c91f63b9736c829bfec81641f38e42e177e05faa/research/moore57-norm120-one-tetrahedron-marked-cover-census.md) leaves exactly the following component-size signatures at the quotient level, with the additional requirement from the opposite tetrahedron where present:
```
R_* sizes     opposite tetrahedron's target components
4+8+8+8       32
4+8+16        32
4+12+12       8+24
12+16         none
4+24          32
28            none
```
Each row is paired with exactly one source size signature in the replay. These are component orders of a cubic graph, not cycle lengths or binary realizations.

One direct constraint on any full packet: if R_* has a tetrahedron, its four mutually disjoint parallel classes contain 32 words. Their union is a union of whole components of the word-deficiency graph. On each component it touches, the four classes give a covering onto K₄; this is the same local covering argument applied to the transposed incidence matrix. Thus, in the 4+12+12 row, the 32 words *must* lie in two components of orders 8 and 24, unlike the three rows with a single order-32 cover. This distinction can be imposed before searching for the six word-coordinate matchings.

The replay below extends the earlier integer quotient solver with one optional pinned column. The marked first row is all zero except k=8 at the order-32 column. When the other shore has a tetrahedron, try every subset of source components of total order 32 divisible into orders individually divisible by four. The column of row degrees is then the indicator of that subset (the transpose row degrees are a_i/4). Retain only exact solutions of the same weighted inner products and degree equations. There is only one order-32 column in a board of size 60. The imposed first-column constraint concerns the unique size-four column, so it does not interfere with permuting remaining equal-size columns.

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
function solve(A,B,pattern,vp){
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
 if(i===0&&k!==pattern[j])continue;if(j===0&&vp&&k!==vp[i])continue;let q=p.map((v,h)=>v+D/b*k*W[h][j]);if(q.some(v=>v>D))continue;
 w.push(k);if(row(j+1,d+k,z+D/b*k*k,q,w))return true;w.pop();}
 return false;
 }return row(0,0,0,Array(i).fill(0),[]);
 }
 go(0);return {nodes,sol};
}
const out=[];
for(const {A,B} of run(1).out){
 if(!B.includes(32))continue;
 const w=B.map(x=>x===32?8:0);
 if(!solve(A,B,w).sol)continue;
 const back=new Set();
 if(B[0]!==4)back.add("none");
 else {
  function go(i,s,z,t){
   if(s===32){
    if(solve(A,B,w,z.concat(Array(A.length-i).fill(0))).sol)back.add(t.join(","));
    return;
   }
   if(i===A.length)return;
   go(i+1,s,[...z,0],t);
   if(i&&A[i]%4===0&&s+A[i]<=32)go(i+1,s+A[i],[...z,1],[...t,A[i]]);
  }
  go(0,0,[],[]);
 }
 for(const p of back)out.push([B.filter(x=>x!==32).join(","),p]);
}
if(JSON.stringify(out)!=='[["4,8,8,8","32"],["4,8,16","32"],["4,12,12","8,24"],["12,16","none"],["4,24","32"],["28","none"]]')throw Error(JSON.stringify(out));
```
