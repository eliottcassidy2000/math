# Conditional norm 120: at most three tetrahedra per deficiency shore

The [eight-vertex covering obstruction](https://github.com/eliottcassidy2000/math/blob/7ace03ef496518fbc07499090ba8aba294cd76ce/research/moore57-norm120-eight-vertex-cover-excludes-seven-k4.md) says that an eight-vertex component can host at most one K₄ source. Apply the [component row census](https://github.com/eliottcassidy2000/math/blob/1695c809491c117fa7cef1654cb2bb1167460856/research/moore57-norm120-six-impossible-seven-size-trichotomy.md) with K the maximum number of tetrahedra on either shore, putting that shore first.

* K=4: all 1,387 size pairs satisfying the component-count and size bounds fail an individual component row test.
* K=5: 445 size pairs reach that test, and only three survive. Their second shore is respectively 4⁵8⁵, 4³8⁶ or 4·8⁷. In particular it has **no** sixteen-vertex component. Each K₄ source requires weighted size 32 from the components it touches, hence at least ceil((8−c_B)/2) eight-vertex contacts, where c_B is the count of K₄ targets. The five sources require at least 10, 15, or 20 such contacts. The other shore can supply only 5, 6, or 7. So all three fail without needing orthogonality tests at size 16.

The outside-contact ledger now gives n₄≤3 and 3n₃+4n₄≤60. Consequently n₃+3n₄≤25 and n₀≥255 (the upper bound 280 is unchanged). This concerns only a conditional squared-norm-120 chart.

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
const a=run(4),b=run(5);
if(a.P!==1039||String(a.ct)!=="1387,0,0"||String(b.ct)!=="445,3,0")throw Error("census");
if(b.out.some(({B})=>B.some(t=>t!==4&&t!==8))) throw Error("new type");
for(const {A,B} of b.out){
 const c=B.filter(t=>t===4).length,r=B.length-c;
 if(5*Math.ceil((8-c)/2)<=r)throw Error("capacity");
 console.log(A,B);
}
```
