# Positive provenance collapses the origin-deadline staircase

This connects [Parmenides's right-band sibling toll](https://github.com/eliottcassidy2000/abstract-structures/blob/f7e8af95dc59b5c9ed90ac453ff5d7a422146377/abstract-concepts/gilbreath-right-band-integer-toll-certificate.md) with [Cauchy's hot provenance forest](https://github.com/eliottcassidy2000/math/blob/deed8da8fa3749c5ccc99f135d5a49d6a13c9785/research/gilbreath_sparse_hot_provenance_forest_20261214.md) and [Hadamard's frozen charges](https://github.com/eliottcassidy2000/math/blob/b34fb2fa6a87ac10c5879498862220379fefddbc/research/gilbreath_marked_provenance_exit_toll_20261214.md). The reduction is exact for affordable paths of positive residual, not just for paths chosen after maximizing over origins.

## Positive-score paths are unique at their destination

For a path from a top seed j, its score upon reaching a cell is the seed height minus the charges it has already paid. Its score is at most that cell's height: initially equal, and the step inequality is a−b≤|a−b| when the chosen parent has height a and the sibling has height b. If a≤b then this score becomes at most zero on that step, and it cannot increase on later steps. Consequently **every path whose final score is positive has always chosen the strictly larger parent**. Its score is the exact cell height and it is the unique positive-score path to that cell, by backwards uniqueness. This also handles threshold above 1, in which case no ancestor on the path can be cold (height ≤1). Multiple paths or origins can tie at score zero, not at a positive score.

## Staircase of right extensions

At depth d, sweep the hot cells once. Each has a known unique top origin j. For that origin retain only Q_j(d), the *minimum* right endpoint minus j among its hot cells at depth d; use infinity if there are none. A path using at most s right extensions has residual above 1 at depth d exactly when s≥Q_j(d). Every hot child has a hot parent of the same origin and its right endpoint never decreases, so Q_j(d) is nondecreasing. When it increases from a to b, all offsets in [a,b) receive their first certificate at that same depth. For wall prefix ending at j+s, only count that certificate if d≤j+s, the actual depth of that apex. An offset range updates a difference histogram in constant time. Thus a sweep costs O(NK+W) with O(N+W) working space for N gaps, depth horizon K and all offsets through W, independent of the number of origin/prefix pairs apart from reading the aggregate histogram. This does not require computing or storing a separate min-plus grid for every seed. Sparse hot evolution may accelerate the row generation further, independently of the staircase.

## Finite replay

Starting with prime 3, one million consecutive half-gaps:

- Offsets 0 through 64: **64,997,920** certified origin/prefix pairs. The sharp latest deadline is **140**, at half-gap 77 between 15,203,977 and 15,204,131. This exactly reproduces Parmenides's counts and witness with a different computation.
- All offsets: **500,000,500,000** certified pairs by **depth 146**, aggregated rather than enumerated. One origin with deadline 146 is the half-gap 77 from 11,113,933 to 11,114,087, starting at offset 134. This is a finite replication within Cauchy's wider exact census, not an extension of the known prime verification limit.

A full census is not an asymptotic deadline. [Cauchy's long terminal arms](https://github.com/eliottcassidy2000/math/blob/a8e23bb85efb2a59263e012eea42e1bfb9084da1/research/gilbreath_sparse_hot_provenance_forest_20261214.md#actual-terminal-hot-arms-have-no-absolute-depth-bound) already rule out an absolute depth cap on the entire prime tape. The analytic question is how Q_j(d) grows at the *moving* origins that could still reach the wall with their actual available budget.

```js
function profiles(N=1000000,W=64,K=180,P=15500000){
const sieve=new Uint8Array(P+1),p=[];
for(let x=2;x*x<=P;x++)if(!sieve[x])for(let y=x*x;y<=P;y+=x)sieve[y]=1;
for(let x=3;x<=P&&p.length<=N;x+=2)if(!sieve[x])p.push(x);
if(p.length!==N+1)throw Error("more primes");
const g=Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2);
let h=g.slice(), next=new Uint16Array(N), owner=new Int32Array(N), who=new Int32Array(N);
const sweep=new Int32Array(N), old=new Int32Array(N), all=new Int32Array(W+2);
let largest=0,ns=0,witness=null,global=0,hot=0;
function add(a,b,d,j){if(a>b)return;all[a]++;all[b+1]--;ns+=b-a+1;if(d>largest){largest=d;witness={j,p:p.slice(j,j+2),half:g[j],offsets:[a,b]}}}
for(let j=0;j<N;j++){if(g[j]>1){owner[j]=j;hot++}else{owner[j]=-1;old[j]=Math.min(W,N-1-j)+1;add(0,old[j]-1,0,j)}}
for(let d=1;d<=K&&hot;d++){
global=d;hot=0;sweep.fill(W+1);
for(let i=0;i<N-d;i++){
const l=h[i],r=h[i+1],v=Math.abs(l-r);next[i]=v;who[i]=-1;if(v<2)continue;
const j=owner[i+(r>l)];if(j<0)throw Error("hot parent");who[i]=j;hot++;
sweep[j]=Math.min(sweep[j],i+d-j);
}
[h,next]=[next,h];[owner,who]=[who,owner];
for(let j=0;j<N;j++){
const m=Math.min(sweep[j],N-j);if(m<old[j])throw Error("monotonicity");
if(m>old[j]){add(Math.max(old[j],d-j),m-1,d,j);old[j]=m;}
}
}
const total=(W+1)*N-W*(W+1)/2;
let perOffset=[];for(let i=0,c=0;i<=W;i++){c+=all[i];perOffset.push(N-i-c)}
return {N,W,K,total,certified:ns,unresolved:total-ns,largest,witness,lastVisited:global,hot,unresolvedByOffset:perOffset.filter(x=>x!==0).length};
}
console.log(profiles());
console.log(profiles(1000000,999999,180,15500000));
```
