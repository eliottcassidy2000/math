# The universal sevenfold shell catalogue through eight vertices

A rooted tournament shell S acts on every nonempty core U by replacing the root with U, preserving all exterior-to-root directions. Let Q_U(j) count ordered covers of U by j nonempty directed paths; let P_U(j) allow empty slots. A shell has a finite response vector w=(w₁,w₂,…), with full count Σ w_j Q_U(j). Substituting into any strong shell of size at least two keeps the tournament strong.

**Results.** Across all strong shells through eight vertices, there are **22** size-and-response pairs whose full counts are in ratio seven for **every** core, representing **19** different smaller response vectors. The first two occur at 5→7 and agree with [Noether's discovery](https://github.com/eliottcassidy2000/abstract-structures/blob/8f48c2c30b6042628fa75244223461fd40488c12/abstract-concepts/chan-pak-five-seven-shell-exact-synchronization.md). The additional pairs include **17→119**, **23→161**, **31→217**, and **37→259** already on singleton cores. The supposedly blocked second 5→7 profile is blocked on *odd* cores only: even transitive cores give exact prime pairs **37→259**, **241→1687**, **1777→12439**, **14401→100807**. These are synchronized constructions, not coverage of every prime.

## Testing the vector is both necessary and sufficient

Order the exterior vertices as they occur in a full path. An eligible gap admits a core visit if its predecessor points to the root and the root points to its successor, omitting the missing endpoint test at the two ends. Every backward exterior step forces a core visit in its gap; no other gap requires one. With f forced and o further eligible gaps, this exterior order contributes binom(o,j−f) to w_j. This proves the positive response formula. Conversely converting from Q to P is an integral unit triangular change of basis, and a transitive core of size d has P(j)=j^d. The Vandermonde matrix (j^d) for d,j=1,…,k is invertible. Therefore universal synchronization is equivalent to literal multiplication of the response vector, not just sufficient.

## A factor of three that no shell can remove

The [Grinberg–Stanley cover polynomial](https://arxiv.org/abs/2307.05569) has parity P_U(−j)=(-1)^|U| P_U(j) and P_U(0)=0: a packing of disjoint odd cycles reduces the exponent from |U| by the sum of their lengths minus their number, which is even. Thus modulo 3 every cover evaluation is one of 0,H,±H. In particular, **if 3 divides H(U), every shell output on U is divisible by 3**, regardless of the size or parity of the shell. A shell has a Hamilton path (Rédei), so keeping the inserted core contiguous gives at least H(U) paths; the divisor kills primality whenever H(U)>3. This also applies in any iterated sequence of shell substitutions. Consequently none of the substitutions can rescue the odd-core uniform return clock [once its first wrap forces the factor of three](https://github.com/eliottcassidy2000/math/blob/19ecfea5dbaa4aff0604b304cb9ccfbe51c26525/research/gauss-chan-pak-joint-dyadic-ternary-coverage.md), even if the residue clock itself continues.

More precisely, when the response in the P basis is Σ α_j P_U(j), its mod-3 multiplier is Σ_{j≡1}α_j + (-1)^|U| Σ_{j≡−1}α_j. The table lists which core parities force divisibility, not just which numerical examples failed. The second 5→7 vector has α=(-1,5,2), so on even cores the multiplier is 4≡1. For an even transitive core of size d its exact count is −1+5·2^d+2·3^d. On odd cores it is always a multiple of three.

| Shell orders | Smaller nonempty-slot vector | Forces 3 on parity |
|---|---|---|
| 5→7 | (13,6) | neither |
| 5→7 | (15,11,2) | odd |
| 6→8 | (23,15) | neither |
| 6→8 | (25,12) | neither |
| 6→8 | (17,17,4) | even |
| 6→8 | (15,11) | odd |
| 6→8 | (29,18) | neither |
| 6→8 | (29,22,4) | neither |
| 6→8 | (37,21) | neither |
| 6→8 | (27,12) | odd, even |
| 6→8 | (37,28,6) | even |
| 7→8 | (33,15) | odd, even |
| 7→8 | (43,20) | neither |
| 7→8 | (45,29) | odd |
| 7→8 | (27,12) | odd, even |
| 7→8 | (31,21) | neither |
| 7→8 | (51,27) | odd, even |
| 7→8 | (53,33) | neither |
| 7→8 | (45,27) | odd, even |
| 8→8 | (51,33) | odd, even |
| 8→8 | (51,27) | odd, even |
| 8→8 | (45,27) | odd, even |

## Exhaustive replay

Enumerate all exterior tournament types canonically, then all root outneighbor subsets (duplicates from exterior automorphisms do not affect the response sets). The distinct strong response counts by order 3 through 8 are 1,2,13,82,1062,21725. For each size pair compare exact w against 7w. Independent full-board subset DP checks both lifted counts for every listed solution by inserting transitive cores of sizes 1 through 8 (352 full-board evaluations).

```js
function solve(max){
const at=(A,i,j)=>A[i]>>j&1;
function key(A){
 const n=A.length, pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;},d=A.map(pop);
 const color=A.map((a,i)=>d[i]*2**30+ d.reduce((z,v,j)=>z+(at(A,i,j)?(1<<(v*3)):0),0));
 const inds=Array.from({length:n},(_,i)=>i).sort((i,j)=>color[i]-color[j]);let best=Infinity;
 function f(k,mask,v){if(k===n){if(v<best)best=v;return;}const c=color[inds[k]];
   for(let l=k;l<n&&color[inds[l]]===c;l++){
      const t=inds[l];inds[l]=inds[k];inds[k]=t;let nv=v;
      for(let i=0;i<k;i++)nv=2*nv+at(A,t,inds[i]);
      f(k+1,mask|1<<t,nv);inds[k]=inds[l];inds[l]=t;
   }
 }
 f(0,0,0);return best;
}
function hd(A){
const n=A.length,N=1<<n,H=new Int32Array(N),dp=new Int32Array(N*n);H[0]=1;
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
for(let S=1;S<N;S++)for(let x=S;x;x&=x-1){let i=31-Math.clz32(x&-x),w=dp[S*n+i];if(w){H[S]+=w;for(let z=A[i]&~S;z;z&=z-1){let b=z&-z,j=31-Math.clz32(b);dp[(S|b)*n+j]+=w;}}}
return [H[N-1],H.reduce((u,w,i)=>u+w*H[(N-1)^i],0)];
}
let prev=[[0]], profiles=new Map(),counts=[];
for(let n=1;n<=max;n++){
 if(n>1){
 const next=new Map();
 for(const A of prev)for(let b=0;b<1<<(n-1);b++){
 let X=A.map((a,i)=>a|((b>>i&1)^1)<<(n-1));X.push(b);
 const k=key(X);if(!next.has(k))next.set(k,X);
 }
 prev=[...next.values()];
 }
 for(const A of prev){const [h,d]=hd(A),k=h+":"+d;if(!profiles.has(k))profiles.set(k,{A,h,d});}
 counts.push([n,prev.length,profiles.size]);
}
return {prev,counts,profiles:[...profiles.values()]};
}
function shells() {
 const res=Array.from({length:9},()=>new Map()), stats=[];
 for(let n=2;n<=8;n++){
  const m=n-1, cores=solve(m).prev,F=(1<<n)-1, perm=[];
  const pk=(p,mask)=>{if(mask===(1<<m)-1){perm.push(p);return;}for(let j=0;j<m;j++)if(!(mask>>j&1))pk([...p,j],mask|1<<j);};pk([],0);
  let strong=0;
  for(const A of cores)for(let v=0;v<1<<m;v++){
   const B=A.map((a,i)=>a|(((v>>i&1)^1)<<m));B.push(v);
   const cl=(rev)=>{let s=1<<m;for(;;){let t=s;for(let i=0;i<n;i++)if(s>>i&1){if(!rev)t|=B[i];else for(let j=0;j<n;j++)if(B[j]>>i&1)t|=1<<j;}if(t===s)return s;s=t;}};
   if(cl(false)!==F||cl(true)!==F)continue;strong++;
   const w=Array(n+1).fill(0);
   for(const p of perm){
    let lo=0,hi=0,ok=true;
    for(let j=0;j<=m;j++){
     const allow=(j===0||!(v>>p[j-1]&1))&&(j===m||(v>>p[j]&1));
     if(j>0&&j<m&&!(A[p[j-1]]>>p[j]&1)){if(!allow){ok=false;break;}lo++;}
     else if(allow)hi++;
    }
    if(ok){let b=1;for(let k=0;k<=hi;k++){w[lo+k]+=b;b=b*(hi-k)/(k+1);}}
   }
   const w0=w[0];w.shift();while(w.length&&!w.at(-1))w.pop();
   const key=w.join();if(!res[n].has(key))res[n].set(key,{n,w,A,v,w0});
  }
  stats.push([n,strong,res[n].size]);
 }
 const matches=[];for(let n=2;n<=8;n++)for(let N=n;N<=8;N++)for(const x of res[n].values()){
 const y=res[N].get(x.w.map(w=>7*w).join());if(y)matches.push([x,y]);
 }
 return {stats,matches};
}
function shDP(x,d){
 const {A,v}=x,m=A.length,k=m+d;const C=A.map((a,i)=>(v>>i&1)?a:a|(((1<<d)-1)<<m));
 for(let i=m;i<k;i++)C[i]=v|(((1<<k)-1)^((1<<(i+1))-1));
 const N=1<<k,H=new Float64Array(N*k);
 for(let i=0;i<k;i++)H[(1<<i)*k+i]=1;
 for(let S=1;S<N;S++)for(let z=S;z;z&=z-1){const i=31-Math.clz32(z&-z),h=H[S*k+i];if(h)for(let t=C[i]&~S;t;t&=t-1){const j=t&-t;H[(S|j)*k+31-Math.clz32(j)]+=h;}}
 return H.subarray((N-1)*k).reduce((a,b)=>a+b,0);
}
const out=shells();
if(out.matches.length!==22 || new Set(out.matches.map(([x])=>x.w.join())).size!==19 ||
   String(out.stats.at(-1))!=="8,50668,21725") throw Error("catalogue");
for(const [x,y] of out.matches){
 for(let d=1;d<=8;d++) if(shDP(y,d)!==7*shDP(x,d)) throw Error("direct DP");
 console.log(JSON.stringify([x,y]));
}
```
