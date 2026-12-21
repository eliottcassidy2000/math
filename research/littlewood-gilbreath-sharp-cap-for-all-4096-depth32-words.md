# Exact cap for the complete depth-32 binary word bank

Follow the [4096 genuine integer stencils](https://github.com/eliottcassidy2000/math/blob/06a947060f805125e0eed866cedb9e91a7e95e9d/research/littlewood-gilbreath-exact-binary-full-shift-and-4096-prime-words.md). For each binary word of length 12 at depth 32, take the least maximum half-gap over all 44-consecutive-prime witnesses in root phase 59 mod60 under a height cutoff. This is a finite prime-adjacency optimum; neither a parity-only event nor an admissible carrier that can skip primes counts.

| Prime endpoint cutoff | Qualifying exact binary windows | Least common half-gap cap | Last words at that cap |
|---:|---:|---:|---:|
| 10^7 | 34,407 | 38 | 1 |
| 10^8 | 279,388 | 23 | 3 |

At 10^7 the bottleneck word is 100111101000 at root 2231519. By 10^8 that same word has a cap-19 witness at 43325819. The bottlenecks change: the last three at cutoff 10^8 are

- 110101000100: root 14205539, endpoint 14206123, cap 23.
- 001100100100: root 35010359, endpoint 35011079, cap 23.
- 010001100100: root 3237539, endpoint 3238163, cap 23.

Exactly four words already occur at cap 7; none at cap 6 in either sample. Below 10^8, cap 15 gives 889 words and cap 18 gives 3040. The qualifying count includes repeated occurrences of the same word; a cap is the largest of all 43 actual half-gaps of the input, not a bound on the already binary output.

The first replay calculates exact absolute differences and uses a decreasing deque to track all 43 half-gaps around an eligible output. The second replay recomputes each window maximum by direct iteration, not using the deque value; independently trial dividing the three late bottlenecks reproduces their full input and exact output. No claim is made about the cutoff's true infinite minimum, or the leading Gilbreath wall.

```js
function capped(N,d,L){
const f=new Uint8Array(1+(N>>1)),p=[];
for(let q=3;q<=N;q+=2)if(!f[q>>1]){p.push(q);if(q*q<=N)for(let j=q*q;j<=N;j+=2*q)f[j>>1]=1;}
const gaps=p.slice(1).map((q,j)=>(q-p[j])/2),A=Int32Array.from(gaps);
for(let r=1;r<d;r++)for(let i=0;i<A.length-r;i++)A[i]=Math.abs(A[i+1]-A[i]);
let h=Array(1<<L).fill(null),word=0,bad=0,Q=[],head=0,tot=0,mid=0;
for(let j=0;j<p.length-d;j++){
 const g=j+d-1;while(Q.length>head&&gaps[Q.at(-1)]<=gaps[g])Q.pop();Q.push(g);if(Q[head]<j-L+1)head++;
 if(j===0){Q=[];head=0;for(let k=0;k<=g;k++){while(Q.length&&gaps[Q.at(-1)]<=gaps[k])Q.pop();Q.push(k);}}
 word=(word>>1)|((A[j]&1)<<(L-1));bad+=+(A[j]>1);if(j>=L)bad-=+(A[j-L]>1);
 if(j>=L-1&&!bad&&p[j-L+1]%60===59){let n=gaps[Q[head]],q=p[j-L+1];tot++;if(!h[word]||h[word][0]>n)h[word]=[n,q,p[j+d]];}
}
return [tot,h];
}
const A=capped(10000000,32,12),B=capped(100000000,32,12);
function hist([n,T]){let a={};for(let x of T)a[x[0]]=(a[x[0]]??0)+1;return [n,a];}
if(JSON.stringify([hist(A),hist(B)])!=="[[34407,{\"7\":4,\"9\":5,\"10\":5,\"11\":18,\"12\":33,\"13\":47,\"14\":94,\"15\":483,\"16\":286,\"17\":394,\"18\":747,\"19\":390,\"20\":479,\"21\":595,\"22\":161,\"23\":114,\"24\":135,\"25\":45,\"26\":14,\"27\":22,\"28\":10,\"29\":9,\"30\":3,\"33\":1,\"35\":1,\"38\":1}],[279388,{\"7\":4,\"9\":5,\"10\":5,\"11\":18,\"12\":33,\"13\":50,\"14\":110,\"15\":664,\"16\":423,\"17\":591,\"18\":1137,\"19\":481,\"20\":382,\"21\":183,\"22\":7,\"23\":3}]]")throw Error("frontier");
const direct=(function capped(N,d,L){
const f=new Uint8Array(1+(N>>1)),p=[];
for(let q=3;q<=N;q+=2)if(!f[q>>1]){p.push(q);if(q*q<=N)for(let j=q*q;j<=N;j+=2*q)f[j>>1]=1;}
const gaps=p.slice(1).map((q,j)=>(q-p[j])/2),A=Int32Array.from(gaps);
for(let r=1;r<d;r++)for(let i=0;i<A.length-r;i++)A[i]=Math.abs(A[i+1]-A[i]);
let h=Array(1<<L).fill(null),word=0,bad=0,Q=[],head=0,tot=0,mid=0;
for(let j=0;j<p.length-d;j++){
 const g=j+d-1;while(Q.length>head&&gaps[Q.at(-1)]<=gaps[g])Q.pop();Q.push(g);if(Q[head]<j-L+1)head++;
 if(j===0){Q=[];head=0;for(let k=0;k<=g;k++){while(Q.length&&gaps[Q.at(-1)]<=gaps[k])Q.pop();Q.push(k);}}
 word=(word>>1)|((A[j]&1)<<(L-1));bad+=+(A[j]>1);if(j>=L)bad-=+(A[j-L]>1);
 if(j>=L-1&&!bad&&p[j-L+1]%60===59){let n=0;for(let z=j-L+1;z<j+d;z++)n=Math.max(n,gaps[z]);let q=p[j-L+1];tot++;if(!h[word]||h[word][0]>n)h[word]=[n,q,p[j+d]];}
}
return [tot,h];
});
if(JSON.stringify(direct(100000000,32,12))!==JSON.stringify(B))throw Error("window maxima");
const pp=[];for(let x=2;x*x<=100000000;x++)if(pp.every(p=>x%p))pp.push(x);
for(let k=0;k<B[1].length;k++){
 const [g,x,e]=B[1][k];if(g!==23)continue;
 let p=[];for(let z=x;z<=e;z+=2)if(pp.every(u=>u*u>z||z%u))p.push(z);
 if(p.length!==44||p.at(-1)!==e||Math.max(...p.slice(1).map((v,i)=>(v-p[i])/2))!==23)throw Error("prime interval");
 let v=p.map(x=>(x-1)/2);for(let i=0;i<32;i++)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
 if(v.some((x,i)=>x!==((k>>i)&1)))throw Error("exact row");
}
```
