# A failed suffix check locates an exact height-three endpoint

The [terminal reset certificate](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) keeps the whole input prefix fixed and varies only the last odd endpoint. Its suffix inequalities are not merely sufficient for a complete reset interval: **they are necessary for that entire response**, and the deepest failed inequality gives the exact rightmost hole.

Use the fixed right edge c_0,c_1,…,c_k, with c_0 odd, c_k=1, and c_i nonnegative even for 0<i<k. Let S=Σc_i. Appending odd q≥c_0 applies t↦|t−c_i| in edge order, starting at q. For each off-wall i define U_i=1+Σ_(j>i)c_j. If all c_i≤U_i, all odd inputs from c_0 through S+1 return 1 and beyond that the response is q−S, as in the original certificate.

Otherwise let j be the **largest** off-wall index with c_j>U_j, and set U=U_j, Q=S+1−2U. Then the maximal contiguous reset interval ending at the top good endpoint is exactly
```
Q, Q+2, …, S+1.
```
At the immediately preceding admissible odd integer, **q=Q−2, the output is exactly 3**. In fact, write P=Σ_(i<j)c_i. The exact left ramp on odd P≤q≤Q is 1+Q−q. This is stronger than saying the inverse test is inconclusive when it encounters a failed inequality. There may still be other, disconnected reset intervals below this top interval.

## Proof

The last map |t−1| equals 1 for even states 0 and 2. Pulling backwards through each later even driver fills a complete interval whenever c_i≤U_i, so at the input of the suffix after j the accepted interval is the entire even [0,U]. For odd endpoints q≥P, the preceding drivers simply subtract, leaving q−P at step j. This is guaranteed because each entry of the preceding partial sum is nonnegative. Consequently the interval accepted by the j-th fold and its suffix is [P+c_j−U,P+c_j+U], on the odd lattice. Its endpoints are Q and S+1 by the definition of U.

For odd P≤q<Q, that fold produces c_j−(q−P)>U. Such an input then subtracts every driver in the suffix without ever changing sign. Its output is c_j−(q−P)−(U−1)=1+Q−q. In particular Q−2 is legitimate since c_j−U is a positive even integer and Q−2≥P≥c_0. This also proves necessity for the whole reset formula. The hole is an odd **candidate endpoint**, not necessarily a prime or the actual next prime. For the previously exhibited c=(29,10,2,2,0,0,1), the deepest failed inequality gives precisely Q=33, the interval 33 through 45, and the hole q=31 of height 3.

## Replay

The finite proof audit checks 137,257 arbitrary even edge words of lengths up to six, with no primality assumption. The theorem itself has no length or height cap.

```js
const count=(()=>{
let count=0;
function check(c){
 const edge=[101,...c,1],S=edge.reduce((a,b)=>a+b,0);
 const f=q=>edge.reduce((x,b)=>Math.abs(x-b),q);
 let U=2,bad=null;
 for(let i=c.length-1;i>=0;i--){
   if(c[i]>U){bad=U;break;}
   U+=c[i];
 }
 if(bad===null){
  for(let q=101;q<=S+9;q+=2)if(f(q)!==Math.max(1,q-S))throw Error(edge);
 }else{
  const top=S+1-2*bad;
  if(top-2<101||f(top-2)!==3)throw Error(edge);
  for(let q=top;q<=S+1;q+=2)if(f(q)!==1)throw Error(edge);
 }
 count++;
}
function go(L,c){if(!L){check(c);return;}for(let b=0;b<=12;b+=2)go(L-1,[...c,b]);}
for(let L=0;L<=6;L++)go(L,[]);
return count;
})();
if(count!==137257)throw Error(count);
```

## Extended actual-prime check

Both the suffix completeness condition and the bound on the authentic next prime passed at **every append depth 2 through 50,004**, up to q=611999. The update runs in place by keeping the old edge entry one step ahead of the new one. This is a finite check of two separate conditions, not an induction.

```js
const r=(()=>{
const N=612000,C=new Uint8Array(N);
for(let p=2;p*p<N;p++)if(!C[p])for(let x=p*p;x<N;x+=p)C[x]=1;
const P=[];for(let p=2;p<N;p++)if(!C[p])P.push(p);
const R=new Int32Array(P.length);R[0]=2;
let worst=Infinity,worstR=null;
for(let d=1;d<P.length;d++){
 let prev=R[0], now=P[d];R[0]=now;
 for(let j=1;j<=d;j++){
  let newV=now-prev;prev=R[j];now=newV<0?-newV:newV;R[j]=now;
 }
 if(now!==1)throw Error(["wall",d,P[d],now]);
 if(d===P.length-1)break;
 let U=2;for(let j=d-1;j>0;j--){
   let b=R[j];if(b>U)throw Error(["suffix",d,j,P[d],b,U]);U+=b;
 }
 let slack=U+P[d]-P[d+1];
 if(slack<worst){worst=slack;worstR=[d,P[d],P[d+1],slack];}
 if(slack<0)throw Error(["next",d,P[d],P[d+1],slack]);
}
return {depth:P.length-1,next:P.at(-1),worstR};
})();
if(r.depth!==50004||r.next!==611999)throw Error(JSON.stringify(r));
```
