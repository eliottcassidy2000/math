# Nine projective columns have exact global product 39,191,040,000

The [nine-column upper bound](./absolute-shtuka-projective-global-product-hnf-certificate.md) is sharp, and its frame is unique up to unimodular change, individual signs and permutation. The exact penalty over the local product is **15**: one surplus factor of 3 and one of 5. A canonical frame extends the [eight-column winner](./absolute-shtuka-projective-prefix-exact-eight-global-product.md) by (1,4); the alternative (1,−2) extension lies in the same equivalence class.

## Exhaustive certificate

The local tail sums at primes 2,3,5,7 are 12,6,3,1, giving the divisor B=2,612,736,000. Check multiples 1 through 15 of B. All are below 2^36, so each candidate has an integral unit pair. The larger HNF chart remains a valid fallback but is not required here. Normalize the pair and keep the incident determinant product at every chosen column. By deletion it cannot exceed P/9,331,200, since deleting that column leaves an eight-column frame. Each remaining orientation is a primitive pair (x,y) in the finite chart, and every new product of determinants must exactly divide the remaining budget. These tests are monotone on extensions; none can discard a frame with the required total. The code checks 14 exclusions and canonicalizes 60 normalized realizations at equality. Products used for modular divisibility are below 2^53 (the largest tested P is below 4·10^10; candidate factors are bounded by the deletion caps before multiplication), so all such computations are exact with JavaScript integers.

This is a sharp global optimization in the determinant model, not an arithmetic height theorem.

```js

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const B=2612736000,Q=9331200;
function test(P,N=9,Q0=Q){
 const cap=Math.floor(P/Q0),div=[];for(let i=1;i*i<=P;i++)if(P%i===0){div.push(i);if(P/i!==i)div.push(P/i);}div.sort((a,b)=>a-b);
 let all=[],nodes=0,charts=[];
 for(const d of div){
 if(d**(N*(N-1)/2)>P)break;
 for(let a=0;a<d;a++)if(gcd(a,d)===1){
  const V=[];for(const y of div){if(y<d)continue;if(d*y>cap)break;for(const z0 of div){
   if(z0<d)continue;if(d*z0>cap||y*z0>cap)break;if((P/d)%(y*z0))continue;
   for(const z of [-z0,z0]){let x=(a*y-z)/d;if(Number.isInteger(x)&&gcd(x,y)===1)V.push([x,y,z0]);}
  }}
  V.sort((b,c)=>b[1]*b[2]-c[1]*c[2]);
  let U=[[1,0],[a,d]],I=[d,d],begin=nodes;
  function go(j,p){
   if(U.length===N){if(p===1)all.push(U.slice());return;}
   const m=N-U.length, K=m*U.length+m*(m-1)/2;if(d**K>p)return;
   for(let i=j;i<V.length;i++){
    const [x,y,z]=V[i];if(y*z>p)break;if(p%(y*z)||I[0]*y>cap||I[1]*z>cap)continue;
    let cs=[y,z],v=y*z,ok=true;
    for(let j=2;j<U.length;j++){
     let t=Math.abs(U[j][0]*y-U[j][1]*x);if(t<d||I[j]*t>cap||v*t>cap||p%(v*t)){ok=false;break;}cs.push(t);v*=t;
    }
    if(!ok)continue;nodes++;for(let k=0;k<I.length;k++)I[k]*=cs[k];I.push(v);U.push([x,y]);go(i+1,p/v);U.pop();I.pop();for(let k=0;k<I.length;k++)I[k]/=cs[k];
   }
  }go(0,P/d);charts.push([d,a,V.length,nodes-begin]);
 }
 }
 return [all,nodes,charts];
}

function canon(A){let best=null;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
 const [a,b]=A[i],[c,d]=A[j], det=a*d-b*c;if(Math.abs(det)!==1)continue;
 for(const s of [-1,1])for(const t of [-1,1]){
  const U=A.map(([x,y])=>{let u=s*(d*x-c*y)*det,v=t*(a*y-b*x)*det;if(u<0||(!u&&v<0)){u=-u;v=-v;}return [u,v];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const k=JSON.stringify(U);if(best===null||k<best)best=k;
 }
}return best;}

for(let m=1;m<=15;m++){
 const [A,n]=test(m*B);
 if(m<15&&A.length)throw [m,A.length];
 if(m===15){
  const C=[...new Set(A.map(canon))];
  if(A.length!==60||n!==45918||JSON.stringify(C)!==JSON.stringify(["[[0,1],[1,-1],[1,0],[1,1],[1,2],[1,3],[1,4],[2,1],[2,3]]"]))throw [A.length,n,C];
 }
}
```
