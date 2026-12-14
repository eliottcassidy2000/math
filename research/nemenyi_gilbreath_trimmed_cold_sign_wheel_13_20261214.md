# Cold-prime sign menu below 1.234 per comparison

For runs of j exact step-two comparisons in consecutive prime gaps with all labels above 13, the number of possible sign words is **O((617/500)^j)**. This improves the [1155-wheel 5/4 bound](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) by adding 13 and using a trimmed, sign-synchronized product. The bound applies to actual runs with no gap cap, but counts admissible sign words rather than their frequency or the longest run. The result does not give a uniform prime-tuple sieve.

## What can be discarded

Let G_p be the directed graph of pairs of units (u,v) modulo p. A signed edge goes to (v,2v−u±2) when the new entry is a unit. For one fixed sign the map is injective, including on restrictions, so unsigned in- and outdegrees are at most two. CRT identifies the joint graph with the product taken **over the same sign** at every p. This is not a product of independent word counts. The directed core is formed by repeatedly removing vertices with zero in- or outdegree in the remaining graph.

Equivalently a vertex lies in the core iff some bi-infinite directed walk visits it. One direction follows because the walks' vertices could never be removed; the other follows by extending in both directions inside the finite core. Thus for computing the final core one may trim at every intermediate product: a bi-infinite walk projects to all factors and remains in their cores. The last product before trimming has 12,057,696 vertices, rather than the full pair-presentation's 33,177,600.

An arbitrary finite walk may leave off-core vertices only at its beginning and end. If its core visit were interrupted by an off-core vertex, the intervening segment could be extended bi-infinitely by following both endpoint core walks. No off-core vertex can repeat on a directed walk, since it would then lie on a cycle. Thus these initial and final off-core segments have total length bounded by an additive constant depending only on the fixed wheel. Their possible choices multiply any exponential bound on the core by only a fixed constant. The proof does not require actual primes to have a left-infinite continuation.

The successive core sizes for primes through 3,5,7,11,13 are **4, 54, 1,344, 83,734, 6,785,646**. The greatest number of length-140 walks from any core vertex is exactly **6,016,160,767,563**, strictly less than (617/500)^140 by an integer comparison. Submultiplicativity of the maximum row sum completes the proof; summing over starting states again costs only a fixed factor. The basic operation is the same carrier separation as in the [graded Collatz transfer](https://github.com/eliottcassidy2000/math/blob/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6/01-canon/theorems/THM-4631-level-factorisation-of-the-compressed-twisted-transfer-operator-of-the-px-plus-1-maps-fast-modes-are-the-doubling-cycles-on-the-units-mod-p-i.md): discard the directions that cannot recur, but synchronize the marks before multiplying two state graphs. This does not identify the cold walk with Collatz or with a Frobenius action.

## Replay (Node.js)

The additions are exact in the integer range of binary64. At every step assert that the largest computed count is a safe integer; the preceding exact step has only nonnegative integer entries, and a sum above that range would be rejected. The final comparison uses BigInt.

```js

function board(W){
 const mod=x=>(x%W+W)%W,gcd=(x,y)=>y?gcd(y,x%y):x;
 const R=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1),
 ix=new Int32Array(W).fill(-1), L=R.length, N=L*L;
 R.forEach((x,i)=>ix[x]=i);
 const e=new Int32Array(2*N).fill(-1);
 for(let a=0;a<L;a++)for(let b=0;b<L;b++)for(let t=0;t<2;t++){
 const c=ix[mod(2*R[b]-R[a]+4*t-2)];if(c>=0)e[2*(a*L+b)+t]=b*L+c;
 }
 return {N,e};
}
function core(B){
 const {N,e}=B;
 const din=new Uint8Array(N), dout=new Uint8Array(N), rev=new Int32Array(2*N).fill(-1), Q=new Int32Array(N);
 for(let i=0;i<N;i++)for(let t=0;t<2;t++){const v=e[2*i+t];if(v>=0){rev[2*v+t]=i;din[v]++;dout[i]++;}}
 let n=0;const live=new Uint8Array(N).fill(1);
 for(let i=0;i<N;i++)if(!din[i]||!dout[i]){live[i]=0;Q[n++]=i;}
 for(let h=0;h<n;h++){const u=Q[h];for(let t=0;t<2;t++){const v=e[2*u+t],w=rev[2*u+t];if(v>=0&&live[v]&&!--din[v]){live[v]=0;Q[n++]=v;}if(w>=0&&live[w]&&!--dout[w]){live[w]=0;Q[n++]=w;}}}
 const ix=new Int32Array(N).fill(-1), f=new Int32Array(2*(N-n)).fill(-1);let j=0;
 for(let i=0;i<N;i++)if(live[i])ix[i]=j++;
 for(let i=0;i<N;i++)if(live[i])for(let t=0;t<2;t++){const v=e[2*i+t];if(v>=0)f[2*ix[i]+t]=ix[v];}
 return {N:N-n,e:f};
}
function product(A,B){
 const N=A.N*B.N,e=new Int32Array(2*N).fill(-1);
 for(let a=0;a<A.N;a++)for(let b=0;b<B.N;b++)for(let t=0;t<2;t++){
 const u=A.e[2*a+t],v=B.e[2*b+t];if(u>=0&&v>=0)e[2*(a*B.N+b)+t]=u*B.N+v;}
 return {N,e};
}

let B=core(board(3));const sizes=[B.N];
for(const p of [5,7,11,13]){B=core(product(B,core(board(p))));sizes.push(B.N);}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq(sizes,[4,54,1344,83734,6785646]))throw Error("trim census");
const {N,e}=B;
let v=new Float64Array(N+1).fill(1),u=new Float64Array(N+1);v[N]=0;
for(let i=0;i<e.length;i++)if(e[i]<0)e[i]=N;
let M=0;
for(let t=1;t<=140;t++){
 M=0;
 for(let i=0;i<N;i++){
  const z=v[e[2*i]]+v[e[2*i+1]];u[i]=z;
  if(z>M)M=z;
 }
 if(!Number.isSafeInteger(M))throw Error("integer guard");
 [v,u]=[u,v];
}
if(M!==6016160767563||BigInt(M)*500n**140n>=617n**140n)throw Error("bound");
console.log(sizes,M);

```
