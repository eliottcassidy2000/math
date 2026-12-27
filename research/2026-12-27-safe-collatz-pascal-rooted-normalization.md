# Pascal-rooted normalization of safe Collatz credit machines

A much smaller exact search space than all K-subsets of candidate credit
marks suffices. For p=log(2)/log(3), define a lattice site (a,b) with
0<=a<=b and a-bp>=0, and directed edges (a,b)->(a+d,b+1),
d=0,1, whenever both sites are legal.

**Normalization theorem:** every K-live-state deterministic automaton
whose accepted words satisfy the prefix slope condition is dominated by
a greedy credit automaton whose marks form a rooted directed animal
of at most K sites in this lattice: every site is reachable from (0,0)
by a lattice path entirely inside the chosen set. Thus the finite
optimization for maximal entropy is over such rooted animals, not
arbitrary subsets of all candidate marks.

Proof: in the trimmed automaton, give each state its minimum incoming
credit a-bp over all walks from the initial state. All prefixes of such
walks must be legal, because the state has an accepting continuation.
Every cycle has strictly positive credit (pump it and use irrationality),
so the minimum is attained by a simple walk of length <K. Furthermore,
every prefix of a minimum-credit witness is a minimum-credit witness
for its own terminal state: replace it by a strictly cheaper walk if
one exists, then follow the same suffix to contradict minimality.
Duplicate marks can be merged because irrationality identifies equal
credit with equal (a,b). Therefore the set of distinct state minima is
rooted in the lattice. The original transition to a state of minimum
credit y from one of minimum credit x labeled d satisfies y<=x+d-p.
Greedy rounding down to the greatest available mark dominates y.
Inducting over a word proves domination by the greedy machine as in
the previous minimum-credit reduction. Greedy machines are safe since
each transition's credit never exceeds the actual accumulated credit.

Conversely each rooted animal gives an admissible safe greedy machine;
every mark is reachable by its exact witness path, and every such
normalized board is in the finite search space. Any smaller animal can
be extended to exactly K sites by adding successive all-one children
of a maximal-depth site, preserving both rootedness and domination.
Hence the maximum entropy over K or fewer states is exactly the
maximum over these K-site rooted animals.

## Exact enumeration

A rooted animal is specified layer by layer. Its next layer is any
nonempty subset of the legal children of the current layer. Stop at
K sites. This is dramatically smaller than the arbitrary credit subsets:
through K=11 the rooted counts are
1,1,1,2,4,7,15,34,74,167,395 (starting K=1);
at K=12 the full unrestricted subset space has 54,627,300 elements,
but the rooted space has only 969.

**Exact result:** the capped +1/-2 grid is still optimal for every
K=12..16, uniquely among the normalized rooted boards.
The previous exhaustive proof covers K=3..11. Each row uses exact
integer spectral separation:

| K | rooted animals | separating radius | max witness iterations |
|---|---:|---:|---:|
|12|969|1.817|53|
|13|2439|1.826|63|
|14|6175|1.833|73|
|15|15651|1.839|84|
|16|39929|1.844|95|

Every comparison of credits uses 3^a versus 2^b, including negative
coefficients via cross multiplication. For each candidate adjacency
matrix A, start v=1 and iterate v<- (I+A)v until the strict positive
Collatz-Wielandt bound separates its spectral radius from the listed
rational threshold. All calculations use BigInt. The grid has the
strict upper-side certificate; every other rooted animal has the
strict lower radius certificate. Therefore these are exact optima,
not numerical power-iteration rankings.

```js
function sign(a,b){let L=3n**BigInt(Math.max(a,0))*2n**BigInt(Math.max(-b,0)),R=3n**BigInt(Math.max(-a,0))*2n**BigInt(Math.max(b,0));return L<R?-1:L>R?1:0}
function check(K,R){const C=[];for(let b=0;b<K;b++)for(let a=0;a<=b;a++)if(sign(a,b)>=0)C.push([a,b]);C.sort((x,y)=>sign(x[0]-y[0],x[1]-y[1]));
const ix=new Map(C.map((x,i)=>[x.join(","),i])),floor=C.map(([a,b])=>[0,1].map(d=>{let j=-1;while(j+1<C.length&&sign(C[j+1][0]-a-d,C[j+1][1]-b-1)<=0)j++;return j}));let count=0,maxiter=0,bestcount=0;
const grid=Array.from({length:K},(_,i)=>[i<2?-1:i-2,Math.min(i+1,K-1)]).flat();
function checkSet(S){count++;S=S.slice().sort((a,b)=>a-b);let t=[];for(let i=0;i<K;i++)for(let d=0;d<2;d++){let m=K-1;while(m>=0&&S[m]>floor[S[i]][d])m--;t.push(m)}
let v=Array(K).fill(1n),best=t.join(",")==grid.join(","),ok=false;bestcount+=+best;
for(let i=0;i<=400;i++){const w=v.map((x,j)=>x+(t[2*j]<0?0n:v[t[2*j]])+(t[2*j+1]<0?0n:v[t[2*j+1]]));if(w.every((x,j)=>best?1000n*x>BigInt(1000+R)*v[j]:1000n*x<BigInt(1000+R)*v[j])){ok=true;maxiter=Math.max(maxiter,i);break}v=w}
if(!ok)throw Error("certificate failed "+K+" "+t)}
function go(b,prev,S){if(S.length===K){checkSet(S);return}let candidates=new Set;for(let a of prev)for(let d=0;d<=1;d++)if(ix.has([a+d,b].join(",")))candidates.add(a+d);let A=[...candidates];function sub(i,T){if(S.length+T.length>K)return;if(i===A.length){if(T.length)go(b+1,T,S.concat(T.map(a=>ix.get([a,b].join(",")))));return}sub(i+1,T);T.push(A[i]);sub(i+1,T);T.pop()}sub(0,[])}go(1,[0],[0]);if(bestcount!==1)throw Error("grid count "+bestcount);return {K,R,count,maxiter,bestcount}}
for(const [K,R] of [[12,1817],[13,1826],[14,1833],[15,1839],[16,1844]])console.log(check(K,R));
```

The original reduction and all-subsets proof are [here](https://github.com/eliottcassidy2000/math/commit/7f717ad803fdda36784fe06e7c86308d121815bb).
The normalization is the missing structural compression: every
minimum-credit witness must retain all of its exact predecessor marks.
It is a state-reachability constraint analogous to a rooted prefix
animal, not a numerical spacing approximation. The optimal grid
must eventually change, since its entropy tends to h_2(2/3) while
safe finer-credit strips approach h_2(p). The first change and
asymptotically optimal animal remain open. No positive Collatz seed
or Gilbreath conclusion follows from these language optima.
