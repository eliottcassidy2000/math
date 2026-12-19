# Eight projective columns cost exactly two extra factors of three

Continue the [six- and seven-column product optimum](./absolute-shtuka-projective-prefix-exact-six-seven-global-product.md). The exact minimum product of absolute determinants of all pairs of eight distinct primitive integral directions is **9,331,200**, attained uniquely up to unimodular change, column signs, and permutation. The separate local lower bound is 1,036,800, so the global penalty is precisely **9**. An attaining frame extends the seven-column optimum by (2,3):
```
(0,1), (1,0), (1,−1), (1,1), (1,2), (1,3), (2,1), (2,3).
```

At p=2 the positive local tails are 7 and 2; at p=3 and p=5 they are respectively 4 and 2, and no other prime has a nonzero required tail. Thus the [local divisor](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) is 2^9·3^4·5^2. The displayed frame has exponents 9,6,2. All smaller feasible products must be one of the eight positive smaller multiples of that divisor. Every multiple through the optimum is below 2^28, forcing a unit pair; in its normalized chart each new column (x,y) must have |xy| dividing the product. The exhaustive replay below checks all eight exclusions and canonicalizes the 13 normalized frames at equality. This is an exact all-prime optimization with no bound assumed on integral coordinates, not a result about the arithmetic height axiom.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function prod(A){let j=1;for(let a=0;a<A.length;a++)for(let b=0;b<a;b++)j*=Math.abs(A[a][0]*A[b][1]-A[a][1]*A[b][0]);return j;}
function test(n,P){
 if(P>=2**(n*(n-1)/2))return [false,"outside exact regime"];
 const div=[];for(let i=1;i*i<=P;i++)if(P%i===0){div.push(i);if(P/i!==i)div.push(P/i);}
 const V=[];for(const x of div)for(const y of div)if(P%(x*y)===0&&gcd(x,y)===1)V.push([x,y],[x,-y]);
 V.sort((a,b)=>Math.abs(a[0]*a[1])-Math.abs(b[0]*b[1]));
 const U=[[1,0],[0,1]];let visited=0;let all=[];
 function f(i,p){
  if(U.length===n){if(p===1)all.push(U.slice());return null;}
  for(let j=i;j<V.length;j++){
   const [x,y]=V[j];if(x*Math.abs(y)>p)break;let c=1;for(const [a,b] of U){c*=Math.abs(a*y-b*x);if(!c||p%c)break;}
   if(!c||p%c)continue;visited++;U.push(V[j]);const r=f(j+1,p/c);U.pop();if(r)return r;
  }return null;
 }
 f(0,P);return [all,visited,V.length];
}

function canon(A){let best=null;for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
 const [a,b]=A[i],[c,d]=A[j], det=a*d-b*c;if(Math.abs(det)!==1)continue;
 for(const s of [-1,1])for(const t of [-1,1]){
  const U=A.map(([x,y])=>{let u=s*(d*x-c*y)*det,v=t*(a*y-b*x)*det;if(u<0||(!u&&v<0)){u=-u;v=-v;}return [u,v];}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const k=JSON.stringify(U);if(best===null||k<best)best=k;
 }
}return best;}

const B=2**9*3**4*5**2;
for(let m=1;m<9;m++)if(test(8,m*B)[0].length)throw m;
const [a]=test(8,9*B);
const C=[...new Set(a.map(canon))];
if(a.length!==13||JSON.stringify(C)!==JSON.stringify(["[[0,1],[1,-1],[1,0],[1,1],[1,2],[1,3],[2,1],[2,3]]"]))throw [a.length,C];
```
