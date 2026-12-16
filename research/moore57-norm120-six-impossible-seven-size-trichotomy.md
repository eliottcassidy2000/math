# Norm 120: six tetrahedra are impossible; seven has three size signatures

Continue [the exact component quotient](https://github.com/eliottcassidy2000/math/blob/0bbb2be90e824be19ac530f5687a48be352e8a83/research/moore57-norm120-component-quotient-k4-bound.md). In any conditional norm-120 chart, a shore cannot have exactly six K₄ deficiency components. If it has seven, the ordered pairs of component-size lists, putting that shore first, must be one of these (superscripts denote multiplicity):
```
(4^7 8^4,    4^7 8^4)
(4^7 16^2,   4^3 8^6)
(4^7 32,     4 8^7)
```
All three admit integral component quotients, so these particular quotient equations alone do not tell us which is realizable by a binary 60-by-60 incidence matrix.

The census uses only the structural facts from the previous note. Enumerate even component sizes at least four summing to 60, with equal component counts across shores. A length-four cubic component is necessarily K₄. The bound a(1+c_B)≤64 and its transpose leave 174 pairs with the first shore having six or seven tetrahedra. For a row component of size a, each block into b must have row sum k with b | ak. Its contributions to degree and quotient norm are k and k²/b. A size-four target has k≤1 and a size-four source has ak/b≤1. Hence each component on either shore must individually attain the two totals 8 and 1+4/a. This is a finite integer recursion after multiplying by the least common multiple D. Equal-size columns are interchangeable for this individual test and can be sorted. Exactly the three displayed signatures survive. Lastly the second solver exhibits an integer quotient for each by requiring all first-shore cross inner products and all reciprocal column degrees. Its symmetry pruning only interchanges equal-sized columns still identical on previous rows.

```js
function run(){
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
 const out=[];let ct=[0,0,0];for(const A of P){if(c(A)<6||c(A)>7)continue;for(const B of P){if(A.length!==B.length||c(B)>7||Math.max(...A)*(1+c(B))>64||Math.max(...B)*(1+c(A))>64)continue; ct[0]++;
 if(!A.every(a=>rows(a,B).length)||!B.every(b=>rows(b,A).length))continue;ct[1]++;out.push({A,B});}}
 return {P:P.length,ct,out};
}
function solve(A,B){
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
 let q=p.map((v,h)=>v+D/b*k*W[h][j]);if(q.some(v=>v>D))continue;
 w.push(k);if(row(j+1,d+k,z+D/b*k*k,q,w))return true;w.pop();}
 return false;
 }return row(0,0,0,Array(i).fill(0),[]);
 }
 go(0);return {nodes,sol};
}
const r=run();
if(String(r.ct)!=="174,3,0"||r.out.some(o=>!solve(o.A,o.B).sol)||r.out.some(o=>o.A.filter(x=>x===4).length!==7)) throw Error("quotient census");
console.log(JSON.stringify(r.out));
```

This is a reduction of the conditional 120-chart to three borderline quotient shapes, not an existence claim for any of them or for Moore-57.
