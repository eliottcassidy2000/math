# Shared-edge tournament carries count modules

Extend [Hardy's marked carry](https://github.com/eliottcassidy2000/math/blob/7d9c14e564563b135ea7870cd50ef3fe6ef765ef/research/hardy-gilbreath-private-bit-graph-and-tournament-closure.md) and [Gauss's shared-edge observer](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6). Reuse the same independent fair edge bits in two independent vertex masks A,B. Conditional signed averaging over edges is 1 iff the named outgoing cuts δ⁺(A), δ⁺(B) agree, and 0 otherwise.

**Theorem.** For uniform masks the joint bias is (2^n+2M)/4^n, where M is the number of nonempty modules of the tournament. A module R is a vertex set such that each outside vertex either points to every member of R or receives an arrow from every member.

Equal-cut masks must be comparable. If u is only in A and v only in B, their arc whichever way it goes distinguishes the cuts. For A⊊B, put R=B minus A and C=V minus B. Then the cuts agree iff R→A and C→R: these rules eliminate exactly the outgoing arcs from A to R and from R to C, respectively. Thus R is a module. Conversely for each nonempty module R the unique increasing pair takes A to be all outside vertices dominated by R and B=A∪R. Counting the reverse pair and the diagonal proves the theorem.

A whole equal-cut fiber is therefore a chain. For its extremes A,B, the intermediate masks are A∪U where U is a final union of strongly connected components of the tournament on R. The fiber size is one plus the number of those components, also correct for R empty. The module is exactly the variable part of a named overlap.

**Independent vertex biases still cannot read path counts.** Let p,q be the common vertex inclusion probabilities in the two masks, while shared edge bits remain fair. Put x=pq, y=(1−p)(1−q), u=p(1−q), v=(1−p)q. A module R of size r dominating d outside vertices contributes x^d y^(n−r−d)(u^r+v^r) to the bias; the diagonal contributes (x+y)^n. This weighs the three shores of the proof. For an indecomposable tournament only singletons and the whole tournament are modules, so the entire two-bias law depends only on the score multiset. Here are two indecomposable examples (row masks of outneighbors, vertex 0 least significant):
```
[36,17,2,7,13,30]    Hamiltonian paths 31
[52,17,2,7,12,30]    Hamiltonian paths 29
```
Both have sorted scores (1,2,2,3,3,4), and fair joint bias 78/4096. Meanwhile Gauss's 48/1024 vs 46/1024 detects eight vs seven modules. Thus this observer and the [minimum bank that counts Hamiltonian paths](https://github.com/eliottcassidy2000/math/blob/7a3fa3b03b9db04c59264c7c14d5c7f0982ae603/research/erdos-tournament-private-carry-minimum-banks-chan-pak.md) retain different information. This is a finite carry model, not a prime-gap law.

Exact replay across all 33,867 labeled tournaments of orders 1–6:
```js
function get(n,k){let T=Array(n).fill(0),e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((k>>e++)&1)T[i]|=1<<j;else T[j]|=1<<i;return T;}
const pop=x=>{let h=0;while(x){x&=x-1;h++;}return h;};
function modules(T){let n=T.length,M=1<<n,r=[];for(let a=1;a<M;a++){let ok=true;for(let i=0;i<n;i++)if(!(a>>i&1)){let b=a&T[i];if(b&&b!==a){ok=false;break}}if(ok)r.push(a);}return r;}
function hams(T){let n=T.length,M=1<<n,dp=Array(M*n).fill(0);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(dp[s*n+i])for(let j=0;j<n;j++)if((T[i]>>j&1)&&!(s>>j&1))dp[(s|1<<j)*n+j]+=dp[s*n+i];return dp.slice(-n).reduce((a,b)=>a+b,0);}
function collision(T){let n=T.length,M=1<<n,ls=new Map;for(let a=0;a<M;a++){let K=0,e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let h=(T[i]>>j&1)?i:j,v=(h===i?j:i);if((a>>h&1)&&!(a>>v&1))K|=1<<e;e++;}ls.set(K,1+(ls.get(K)||0));}return [...ls.values()].reduce((a,b)=>a+b*b,0);}
let checks=0,ex=[];
for(let n=1;n<=6;n++){const d=new Map;for(let k=0;k<(1<<(n*(n-1)/2));k++){
 const T=get(n,k), c=modules(T).length;
 if(collision(T)!==(1<<n)+2*c)throw Error([n,k]);checks++;
 if(c===n+1){let s=T.map(pop).sort().join(), h=hams(T);if(d.has(s)&&d.get(s)[1]!==h&&ex.length===0)ex=[n,s,d.get(s),[k,h,T]];if(!d.has(s))d.set(s,[k,h,T]);}
}}
if(checks!==33867||ex[0]!==6||ex[2][1]!==31||ex[3][1]!==29)throw Error("audit");
```
