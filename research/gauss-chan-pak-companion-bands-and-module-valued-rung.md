# Exact Chan–Pak bands with the higher path-cover counts frozen

A marked rung needs more than its Hamilton count. Here there is an exact finite band where **the Hamilton count varies by two while every higher ordered path-cover count stays fixed**, and a way to carry those bands through a repeatable anchored tournament construction.

For a tournament U use F_q(U) for ordered covers in q labeled directed paths, with empty slots allowed; P_r uses r nonempty slots. Then F_q=sum_r binom(q,r) P_r, and H=P_1=F_1. Exact bands are:

| Size | Hamilton counts | Common formula for F_q, where h=H |
|---:|---|---|
| 3 | 1, 3 | q³+(h−1)q |
| 5 | 11, 13, 15 | q⁵+8q³+(h−9)q |
| 7 | 91,93,95,97,99 | q⁷+20q⁵+60q³+(h−81)q |
| 9 | 2397,2399,…,2413 | q⁹+52q⁷+598q⁵+1442q³+(h−2093)q |

The complete unlabeled census through seven orders verifies that the 3- and 5-choice bands are the respective maxima at orders five and seven, even allowing a nonconsecutive fiber. At order nine the nine witnesses certify a lower bound only. Under [homogeneous substitution](https://github.com/eliottcassidy2000/math/blob/fdbcaef0b66278dd24692a17f4896f4501719c52/research/chan-pak-seven-port-quotient-signatures-paley-carousel.md), adjacent choices differ by exactly 2F_q(S) for any marked host S: all skeletons with at least two runs through the module cancel, while a single run contracts to the old marked vertex. This preserves a known correction in every later path-cover read, rather than pretending the full count alone is sufficient.

## Put arbitrary tournament modules in the anchor-chain gaps

In [Riemann's anchor chain](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md), replace each nonempty transitive gap by an arbitrary tournament U, still giving it uniform forward arcs to earlier and later blocks. Keep only the consecutive-anchor arcs reversed. Let h=H(U), f=F_2(U); use the same state (A,O,E,P), with H=A+2E+P and S=A+O+E+P. Then the full update is

    empty gap:     (H, A+E, O, P)
    nonempty U:    (h H, 0, 0, f S).

To see why, an odd cycle crossing a reversed anchor edge uses a contiguous backward run. Its forward part visits an ordered path on a subset of each intervening module; unused vertices in the same module can carry their own internal odd-cycle pack. The unconstrained parity weight of this split is F_2(U). The signed parity weight is
`sum_{X⊆U} (−1)^|X| H(X) H(U−X)=0`
for *every* nonempty U, including even orders. Indeed the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569) gives F_(-1)(X)=(−1)^|X|F_1(X), and splitting slots into two colors gives the binomial convolution F_a * F_b=F_(a+b) as a polynomial identity on induced subgraphs. Apply a=−1,b=1. Thus the forward path's required parity costs exactly half the total weight as soon as one module is nonempty; the odd-cycle factor 2 cancels that half. An unvisited module supplies h. This proves the exact update, with the old purely empty cases unchanged.

As a result any one of the nine modules gives a physical terminal digit. With empty incoming state aside from A=1, the nine strong tournaments obtained have counts 40845,40851,…,40893. In a general incoming state the step between neighboring digits is 2(H+2S). After the 13-zero reset the next surviving vector is (47 h,56 f) times the old covector 47A+56P, so repeat blocks multiply that covector by 2209h+3136f. The nine modules supply nine exact consecutive choices with multiplier step 16962. Ordinally padding a module with b transitive vertices preserves h and replaces f by 2^b f, allowing independent dyadic dilation of the second register.

These are physical constructions and an exact reusable two-register extension of the tower analogy. They do not supply overlapping windows for every odd target; the dependency on the transmitted registers is still real.

## Replay

Use zero-based outgoing bitmasks. Here are the seven- and nine-site boards in the displayed count order:

```js
const G7=[[96,33,35,71,79,24,38],[80,97,3,103,78,21,36],[16,97,67,7,14,93,25],[80,97,3,71,14,93,20],[32,49,67,7,109,76,11]];
const G9=[[312,349,385,340,420,14,53,107,224],[360,281,123,432,161,194,410,263,52],[268,457,418,212,167,139,309,65,184],[224,165,345,419,267,404,186,20,195],[396,133,360,98,335,211,387,28,170],[252,389,424,322,334,154,166,280,97],[400,53,297,403,452,281,175,38,194],[80,141,113,37,298,387,314,93,143],[232,465,131,358,141,150,436,264,53]];
function gapBoard(gaps){
 const N=1+gaps.reduce((n,x)=>n+x.length+1,0),A=Array.from({length:N},(_,i)=>((1<<N)-1)^((1<<(i+1))-1));
 let a=0;
 for(let G of gaps){
  let b=a+G.length+1;A[a]^=1<<b;A[b]|=1<<a;
  let block=((1<<G.length)-1)<<(a+1);
  for(let i=0;i<G.length;i++)A[a+1+i]=(A[a+1+i]&~block)|(G[i]<<(a+1));
  a=b;
 }
 return A;
}
function Hsets(A){
 const n=A.length,N=1<<n,D=new Float64Array(N*n),H=new Float64Array(N);H[0]=1;
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){let v=D[s*n+i];if(!v)continue;H[s]+=v;for(let t=A[i]&~s;t;t&=t-1){let l=t&-t,j=31-Math.clz32(l);D[(s|l)*n+j]+=v;}}
 return H;
}
function hpair(G){let H=Hsets(G),N=H.length-1,f=0;for(let s=0;s<=N;s++)f+=H[s]*H[N^s];return [H[N],f];}
function transfer(gaps){
 let [A,O,E,P]=[1,0,0,0];
 for(let G of gaps){
  let H=A+2*E+P,X=A+O+E+P;
  if(G.length){let [h,f]=hpair(G);[A,O,E,P]=[h*H,0,0,f*X];}
  else [A,O,E,P]=[H,A+E,O,P];
 }
 return A+2*E+P;
}

console.log(G7.map(hpair), G9.map(hpair));
console.log(G9.map(U=>transfer([U])));
```

Exact small-board replay tested the module transfer on 591 three-gap boards (orders at most 17), including empty gaps and cyclic even- and odd-order gap modules. To check the claimed profiles, F_1 and F_2 use hpair above; the coefficient of q^(n−2) is twice the directed-triangle count. At n=9, coefficient q⁵ is twice the directed 5-cycle count plus four times the number of unordered disjoint triangle pairs. Twice the 5-cycle count is sum_{|X|=5}(H(X)−1) minus 30 times the triangle count. The remaining two coefficients follow from F_1 and F_2. This supplies a literal verification of every witness independent of the search.

For the exact order-seven maximum, the following unlabeled census groups by triangle count and P_2; these two numbers determine all companion P_r for n=5 or n=7.

```js
function census(maxn){
 let reps=[[]],counts=[],data=[];
 function canon(A){
  const n=A.length,deg=A.map(x=>{let y=x,q=0;while(y){q++;y&=y-1;}return q;});
  const ds=deg.slice().sort((a,b)=>a-b),perm=[],used=Array(n).fill(false);let best=Infinity;
  function rec(i){
   if(i===n){let z=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)z=(z<<1)|((A[perm[j]]>>perm[k])&1);best=Math.min(z,best);return;}
   for(let j=0;j<n;j++)if(!used[j]&&deg[j]===ds[i]){perm.push(j);used[j]=true;rec(i+1);used[j]=false;perm.pop();}
  }
  rec(0);return best;
 }
 function read(A){
  const n=A.length,N=1<<n,D=new Float64Array(N*n),H=new Float64Array(N);H[0]=1;
  for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++){let v=D[s*n+i];if(!v)continue;H[s]+=v;for(let t=A[i]&~s;t;t&=t-1){let l=t&-t,j=31-Math.clz32(l);D[(s|l)*n+j]+=v;}}
  let t3=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(H[(1<<i)|(1<<j)|(1<<k)]===3)t3++;
  let P2=0;for(let s=1;s<N-1;s++)P2+=H[s]*H[(N-1)^s];return [H[N-1],t3,P2];
 }
 for(let n=1;n<=maxn;n++){
  let next=new Map();
  for(let A of reps)for(let x=0;x<1<<(n-1);x++){let B=A.map((y,i)=>y|((x>>i&1)<<(n-1)));B.push(((1<<(n-1))-1)^x);let k=canon(B);if(!next.has(k))next.set(k,B);}
  reps=[...next.values()];counts.push(reps.length);
  if(n!==5&&n!==7)continue;
  let groups=new Map();
  for(let A of reps){let [h,t,p]=read(A),key=[t,p].join();if(!groups.has(key))groups.set(key,new Map());groups.get(key).set(h,A);}
  let longest=[],maxfiber=0;
  for(let [k,M]of groups){maxfiber=Math.max(maxfiber,M.size);for(let h of M.keys())if(!M.has(h-2)){let seq=[];for(let x=h;M.has(x);x+=2)seq.push([x,M.get(x)]);if(!longest.length||seq.length>longest[0].seq.length)longest=[];if(!longest.length||seq.length===longest[0].seq.length)longest.push({k,seq});}}
  data.push({n,maxfiber,best:longest});
 }
 return {counts,data};
}
console.log(census(7));
```
