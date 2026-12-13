# Known-word certificates for length-three Lucas bands

[Weil's length-two certificate](https://github.com/eliottcassidy2000/math/commit/87ed1073b3288a07d8ffe88c252ad022b1172f80) is a graph independent-set problem after a local parity gate. Length three is not a graph problem: a true ternary obstruction survives. Nevertheless four optimization states suffice to find a shortest certificate. For a full path of length-three intervals on N sites and independent fair top marks, the exact limiting fraction of sites in a shortest certificate is

    885/1664 = 0.5318509615… .

More precisely the expected size is (885/1664)N+O(1). This is offline certification of a known word, not worst-case learning or prime-gap modeling. Full length-three paths occur for Lucas width N=2^k+2, when all starts 0,…,N−3 are submasks of N−3.

## Translate around the actual word

For a Boolean polynomial H and actual word z, replace each hidden coordinate by z_i+y_i, leaving disclosed coordinates unchanged. A reveal set is a certificate precisely when no nonempty hidden subset S supports a nonzero mixed coefficient (the coefficient of ∏_{i∈S} y_i in the full translated polynomial). Terms on other subsets disappear on fixing the disclosed y to zero. Thus shortest certificates are complements of maximum-weight independent sets in this derivative-support hypergraph, where an independent set contains none of its edges. This agrees with the [free-rank cancellation method](https://github.com/eliottcassidy2000/math/commit/f5993c5bf44dd5b77cc3f66b7a9628df39ce9181) but tests all reveal sets against one precomputed obstruction system. For intervals of length a every derivative support lies within a span of a sites. Keeping the last a−1 omission flags therefore gives a linear scan for fixed a (weighted too), with explicit finite-state growth in a. One simply attaches each forbidden support to its rightmost site.

For length-three full paths, write the actual five bits around i as (a,b,c,d,e), padding by zeros. Let u,v indicate whether i−2,i−1 were omitted. Omitting i is legal exactly when

    ab + bd + de = 0 mod 2,
    v(a+d) = 0 mod 2,    ub = 0,    uv = 0.

The three pair/triple tests correspond respectively to {i−1,i}, {i−2,i}, and {i−2,i−1,i}. For indices outside the interval no omission is allowed. Zero padding handles the missing starts automatically. At the all-zero word all single and pair tests vanish, but three consecutive sites cannot all be hidden. The minimum certificate is exactly floor(N/3) in that case. For nonfull start sets too, each contribution to a derivative is simply enabled only when its start is present.

## Exact mean by a finite max-plus chain

The four dynamic entries are best omission totals for their last two flags. Subtract their common maximum at each step; the subtracted increment is 0 or 1. The fair random chain state is the four most recent actual bits before drawing the next bit, and the four normalized entries. The initialization permits only past flags 00, with the two boundary actual bits zero. The closure contains 74 states; 71 form a unique aperiodic recurrent component. The unused lookahead at the right boundary changes at most the last two reward increments. The stationary mean reward is exactly 779/1664, giving the complement fraction above. The finite recurrent chain has exponential mixing, so the initial and terminal contribution to the mean is O(1). The same finite chain with transition probabilities p and 1−p gives a rational stationary coefficient at every 0<p<1; no change of state graph is needed.

The replay below checks the graph and stationary value using exact integer elimination. Independently, all 510 words through N=8 and every reveal set were compared with exhaustive Boolean completions.

```js
const neg=-9999;
function step(bits,D,e){
 const a=bits>>3&1,b=bits>>2&1,d=bits&1;
 const F=[neg,neg,neg,neg];
 for(let j=0;j<4;j++)if(D[j]>neg){
   const u=j>>1,v=j&1;
   F[2*v]=Math.max(F[2*v],D[j]);
   if(!(a*b^b*d^d*e)&&!(v&&(a^d))&&!(u&&b)&&!(u&&v))
     F[2*v+1]=Math.max(F[2*v+1],D[j]+1);
 }
 const m=Math.max(...F);
 return [(2*bits+e)&15,F.map(x=>x===neg?neg:x-m),m];
}
const states=[],ids=new Map(),T=[],R=[];
function ix(b,F){const k=[b,...F].join(",");if(!ids.has(k)){ids.set(k,states.length);states.push([b,F]);}return ids.get(k);}
for(let b=0;b<4;b++)ix(b,[0,neg,neg,neg]);
for(let j=0;j<states.length;j++){
 T[j]=[];R[j]=[];
 for(let e=0;e<2;e++){const [b,F,m]=step(...states[j],e);T[j][e]=ix(b,F);R[j][e]=m;}
}
function reach(i){const s=new Set([i]);for(const j of s)for(const k of T[j])s.add(k);return s;}
const S=[...reach(3)].sort((a,b)=>a-b);
if(states.length!==74||S.length!==71||!states.every((_,i)=>reach(i).has(3))
   ||!S.some(i=>T[i].includes(i)))throw Error("classes");
const N=S.length,I=new Map(S.map((s,j)=>[s,j]));
const A=Array.from({length:N},()=>Array(N+1).fill(0n));
for(let j=0;j<N;j++){A[j][j]-=2n;for(const k of T[S[j]])A[I.get(k)][j]++;}
A[N-1]=Array(N+1).fill(1n);
let old=1n;
for(let k=0;k<N-1;k++){
 let i=k;while(A[i][k]===0n)i++;
 [A[i],A[k]]=[A[k],A[i]];const p=A[k][k];
 for(let i=k+1;i<N;i++){for(let j=k+1;j<=N;j++){
   const n=A[i][j]*p-A[i][k]*A[k][j];if(n%old)throw Error("elimination");
   A[i][j]=n/old;
 } A[i][k]=0n;}
 old=p;
}
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function rat(a,b){let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g];}
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
const W=Array(N);
for(let i=N-1;i>=0;i--){
 let x=[A[i][N],1n];
 for(let j=i+1;j<N;j++)x=add(x,[-A[i][j]*W[j][0],W[j][1]]);
 W[i]=rat(x[0],x[1]*A[i][i]);
}
let mean=[0n,1n];
for(let j=0;j<N;j++)mean=add(mean,[W[j][0]*BigInt(R[S[j]][0]+R[S[j]][1]),2n*W[j][1]]);
if(mean[0]!==779n||mean[1]!==1664n)throw Error("stationary mean");
```
