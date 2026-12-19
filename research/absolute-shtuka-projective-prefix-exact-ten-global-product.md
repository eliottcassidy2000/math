# The locked tenth extension is the unique unrestricted product optimum

The [locked extension from nine](./absolute-shtuka-projective-exact-nine-to-ten-marked-extension.md) is globally optimal: the minimum product is **790,091,366,400,000**, sixty times the separate local lower bound. Its frame is unique up to unimodular change, column signs and permutation. In one normalized chart the frame is
```
(1,0),(0,1),(1,1),(1,−1),(1,2),(1,−2),(2,1),(2,−1),(1,3),(2,3).
```
Exactly two deletions leave a nine-column optimum: (2,−1) and (2,3) in this chart. The full list of incident products, in the same order, is 36,8,36,360,360,12600,7200,20160,12600,20160. The local product has exponents 16,8,4,2 at 2,3,5,7; the excess factor 60 uses only already-present primes.

## Exact sparse search

At all multiples 1 through 60 of the local divisor B=13,168,189,440,000, P<2^45; at least one pair has determinant one. In its normalized chart each remaining direction has coordinates (x,±y), x,y>0 and coprime, with xy dividing P. Deleting any column leaves product at least Q=39,191,040,000 by the [nine-column optimum](./absolute-shtuka-projective-prefix-exact-nine-global-product.md). So all incident products are bounded by C=floor(P/Q), and xy≤C.

In the resulting list, two candidate vertices with anchor products t,u and absolute pair determinant d may coexist only if t u d divides P and both t d,u d≤C. These tests give the directed forward adjacency lists. Intersect the surviving list with that of each selected vertex, retaining the product of its determinants to all chosen vertices and the two anchors. Reject when any incident product exceeds C or when the proposed new factors do not divide the remaining budget. At size ten the remaining budget must be exactly one. All conditions are necessary for every frame of product P, and acceptance gives that product by construction. The certificate excludes the 59 smaller multiples and canonicalizes the 34 normalized frames at equality. All tested budgets are exact integers below 2^53; the pair-screen multiplications t u d are only used after both caps pass.

```js

const B=13168189440000,Q=39191040000;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function divisors(P){
 let n=P,D=[1];for(let p=2;p*p<=n;p++)if(n%p===0){let b=1,T=D.slice();while(n%p===0){n/=p;b*=p;for(const d of T)D.push(b*d);}}
 if(n>1)D.push(...D.map(d=>d*n));return D.sort((a,b)=>a-b);
}
function test(P){
 const cap=Math.floor(P/Q),D=divisors(P).filter(d=>d<=cap), V=[];
 for(const x of D)for(const y of D){const t=x*y;if(t>cap)break;if(P%t===0&&gcd(x,y)===1)V.push([x,y,t],[x,-y,t]);}
 V.sort((a,b)=>a[2]-b[2]);
 const A=V.map(()=>[]);
 for(let i=0;i<V.length;i++){const [x,y,t]=V[i];for(let j=i+1;j<V.length;j++){
  const [a,b,u]=V[j];if(t*u>P)break;let d=Math.abs(x*b-y*a);
  if(d>0&&d*u<=cap&&d*t<=cap&&P%(t*u*d)===0)A[i].push([j,d]);
 }}
 let I=[],U=[],out=[],calls=0;
 function f(C,p,dx,dy){
  if(U.length===8){if(p===1)out.push([[1,0],[0,1],...U.map(j=>V[j].slice(0,2))]);return;}
  if(C.length<8-U.length)return;
  calls++;
  for(let i=0;i<C.length&&C.length-i>=8-U.length;i++){
   const [j,v,dd]=C[i],[x,y]=V[j],z=Math.abs(y);
   if(p%v||dx*z>cap||dy*x>cap||dd.some((d,k)=>d*I[k]>cap))continue;
   const p2=p/v,E=A[j],D2=[];
   for(let a=i+1,b=0;a<C.length&&b<E.length;){
    const [k,w,di]=C[a],[l,d]=E[b];
    if(k<l){a++;continue;}if(k>l){b++;continue;}
    if(w*d<=cap&&p2%(w*d)===0&&v*d<=cap)D2.push([k,w*d,[...di,d]]);
    a++;b++;
   }
   for(let k=0;k<I.length;k++)I[k]*=dd[k];I.push(v);U.push(j);f(D2,p2,dx*z,dy*x);U.pop();I.pop();for(let k=0;k<I.length;k++)I[k]/=dd[k];
  }
 }
 f(V.map((x,j)=>[j,x[2],[]]),P,1,1);
 return [out,calls,V.length];
}
function canon(A){let best=null;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
 const [a,b]=A[i],[c,d]=A[j], det=a*d-b*c;if(Math.abs(det)!==1)continue;
 for(const s of [-1,1])for(const t of [-1,1]){
  const U=A.map(([x,y])=>{let u=s*(d*x-c*y)*det,v=t*(a*y-b*x)*det;if(u<0||(!u&&v<0)){u=-u;v=-v;}return [u,v];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const k=JSON.stringify(U);if(best===null||k<best)best=k;
 }
}return best;}

for(let m=1;m<=60;m++){
 const [A,n,V]=test(B*m);
 if(m<60&&A.length)throw [m,A.length];
 if(m===60){
  const keys=[...new Set(A.map(canon))];
  if(n!==9835||V!==5450||A.length!==34||JSON.stringify(keys)!==JSON.stringify(["[[0,1],[1,-1],[1,0],[1,1],[1,2],[1,3],[1,4],[2,1],[2,3],[2,5]]"]))throw [A.length,n,V,keys];
  const products=A[0].map(([a,b],i)=>A[0].reduce((s,[x,y],j)=>i===j?s:s*Math.abs(a*y-b*x),1));
  if(products.join()!=="36,8,36,360,360,12600,7200,20160,12600,20160")throw products;
 }
}
```

This settles the unrestricted ten-column product in the ordinary determinant model, not the global arithmetic height estimate.
