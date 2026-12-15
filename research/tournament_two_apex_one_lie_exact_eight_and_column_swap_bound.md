# Two new tournament vertices: eight reads with one wrong reply

**Scope.** The old labeled tournament is trusted. An adversary can replace at most one seam reply by any answer of its alphabet. A seam reads the signless sum of the four cross arcs of a partition into two pairs, modulo 4 unless otherwise stated. The unknowns are all arcs incident to the two new vertices, including their mutual arc.

This answers the finite noisy version of [Gauss's one-apex stopping law](https://github.com/eliottcassidy2000/math/blob/eea488cc567300f07baad78c849753228ffe0222/research/tournament_adaptive_apex_star_pair_sum_exact_mean_20261215.md). [Euler's concurrent clean batching](https://github.com/eliottcassidy2000/math/blob/4cf11764f7c9106bab01549e333ccf8805c8cb7b/research/tournament-two-apex-four-by-two-mean-and-asymptotic-bank.md) already improves the all-order clean mean.

## Exact two-over-three result

With three old vertices there are 7 unknown bits and 15 distinct nonconstant seam masks. Enumeration gives:
- **Clean, all modulo 4:** five reads in the worst case and mean 65/16 for uniform unknown bits. **Clean, all exact sums:** worst case five and mean 129/32.
- **One wrong reply allowed anywhere:** eight is the exact worst case. Eight can be achieved using all modulo-4 answers and **no repeated query along a path**. Seven is impossible even allowing repetitions and making **all** sums exact.
- **Strict serial comparison:** the clean optimal mean of separate star reads is 41/8 and the worst case is seven. With one shared lie, if the first new vertex must be fully certified before the second is probed, and the protocol does not reopen the first stage, the worst case is at least ten, even with repeats.

The serial noisy lower bound is elementary. In the first three-bit star take a truthful input with two equal bits and a third opposite. Every bit flip must change at least two replies along the truthful path, since otherwise the alternative input can mimic the entire path with at most one lie. Three pair sums would then have to be the three different pairs. But complementing all bits changes only the equal-pair reply, so the true path takes at least four. The lie is still available. On the second four-bit star the clean worst-case cost is four, so with one lie it takes at least six: truncate the last two queries on truthful prefixes, since opposite candidates with one lie left each cannot be separated by two queries. The second stage may tailor its tree to the first board, but its remaining four bits are free.

## All-order column-swap obstruction

Write column i for the two arcs from the new vertices to old vertex i. Four-unknown queries are complete two-column rectangles; they cannot see a swap of the bits within an individual mixed column. Every other query has at most two unknown old-to-new arcs, touching at most two column-swaps. It may in addition query the mutual arc. This distinction is unaffected by exact versus modular answers.

For a fixed one-lie bank, let F be the count of four-unknown rectangle reads and T of all other reads. A single old-to-new arc flip must alter at least three replies, so 4F+2T≥6k for k old vertices. For each column, choose two possible boards that differ only by swapping its unequal bits; they too must differ in three replies. Rectangles contribute none and a thin query at most two of the chosen swaps, so 2T≥3k. Combining gives at least **ceil(9k/4)** fixed reads.

For an adaptive tree, follow any truthful path on a board with s mixed columns. An alternative board cannot differ on just zero or one replies along this path. The same two counts give 4F+2T≥4k and 2T≥2s. The truthful path therefore uses at least **ceil(k+s/2)** reads. In particular the worst case is at least ceil(3k/2), and the truthful-path mean on uniform unknown bits is at least 5k/4 (the average of the ceilings is slightly stronger). These counts are not an all-order matching upper bound and do not assume that the adversary actually lies.

## Computational certificate

Enumerate the three pair partitions of every four-set and keep one mask per distinct collection of unknown edges. A known offset gives an answer relabeling (cyclic in the mod-4 case); different known offsets do not change adversarial power. Collapse all replies that are impossible truthfully to a single branch that spends the lie without filtering the zero-lie candidates. For candidate sets A with zero mismatches, B with one mismatch and reply fiber C, the exact successor is (A∩C,(B∩C)∪(A∖C)). Stop only when the union has size at most one. The clean recursion minimizes mean and worst depth separately. The noisy lower search counts both children sets and allows repetitions; the no-repeat upper tracks the available-query bitmask. Numeric pruning only uses necessary conditions (one truthful and one other candidate need at least two queries; two truthful candidates need at least three; each reply has bounded alphabet).

## Archive transfers

- [November four-letter two-apex grammar](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/05-knowledge/results/session191_tournament_growth_20261104/two_apex/TWO_APEX.md): a contact column is a four-state letter, not a single bit. The rectangle quotient merges its two mixed letters; the older Hamilton-path transfer still needs them distinct.
- [Paired tournament catalog](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/session197/path-polynomials/PAIRED_CATALOG_README.md): keep the physical paired witness in addition to its reported numerical image. This does not make the older polynomial's coverage or its prime threshold transferable to seams.
- [Additive all-trit seam distance](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/additive_seam_full_trit_distance_20261213.md): compare differing edge-support and differing replies. Here whole rectangles cancel specific two-edge changes, so the edge-incidence lower bound needs the additional column-swap count.

~~~js
function build(k,exact) {
 const n=k+2,E=2*k+1,N=1<<E, bits=(u,v)=>{
 if(u>=k&&v>=k)return 1<<(2*k);if(u<k&&v<k)return 0;
 const h=Math.max(u,v),j=Math.min(u,v);return 1<<((h-k)*k+j);};
 const M=new Set();
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
  for(let [u,v,w,z] of [[a,b,c,d],[a,c,b,d],[a,d,b,c]]){
   const m=bits(u,w)|bits(u,z)|bits(v,w)|bits(v,z);if(m)M.add(m);
  }
 }
 const masks=[...M],Q=masks.map(m=>{
  let ans=Array(exact?5:4).fill(0n);
  for(let x=0;x<N;x++){let s=pc(x&m);ans[exact?s:s%4]|=1n<<BigInt(x);}
  return ans.filter(Boolean);
 });
 return {Q,N,masks};
}
function pc(a){let z=0;while(a){a&=a-(typeof a==='bigint'?1n:1);z++;}return z}
function clean(k,ex){
 const {Q,N,masks}=build(k,ex), F=(1n<<BigInt(N))-1n, M=new Map();
 function opt(C){
  if(!(C&(C-1n)))return [0,0];
  if(M.has(C))return M.get(C);
  let me=Infinity,d=Infinity,n=pc(C);
  for(const q of Q){
   const p=q.map(a=>a&C).filter(Boolean);if(p.length<=1)continue;
   let mm=n,dd=0;
   for(const a of p){let [u,v]=opt(a);mm+=u;dd=Math.max(dd,v);}
   me=Math.min(me,mm);d=Math.min(d,dd+1);
  }
  M.set(C,[me,d]);return [me,d];
 }
 const result=opt(F);
 return {k,ex,types:masks.length,result,visited:M.size};
}

function robust(k,ex,D){
 const {Q,N}=build(k,ex),F=(1n<<BigInt(N))-1n;const memo=Array.from({length:D+1},()=>new Map());let visits=0;
 function cost(A,B,d){
  const C=A|B;if(!(C&(C-1n)))return true;
  if(d===0||(d<=2&&(A&(A-1n)))||(d===1&&A))return false;
  if(pc(C)>(ex?5:4)**d)return false;
  const key=A|(B<<BigInt(N));if(memo[d].has(key))return memo[d].get(key);++visits;
  for(let q of Q){
   let next=q.map(C=>[A&C,(B&C)|(A&(F^C))]);if(q.length<(ex?5:4)&&A)next.push([0n,A]);
   if(next.some(([x,y])=>x===A&&y===B))continue;
   next.sort(([a,b],[c,d])=>(pc(c)*6+pc(d))-(pc(a)*6+pc(b)));
   if(next.every(([a,b])=>cost(a,b,d-1))){memo[d].set(key,true);return true;}
  }
  memo[d].set(key,false);return false;
 }
 return {k,ex,D,possible:cost(F,0n,D),visits};
}
function distinct(k,ex,D){
 const {Q,N}=build(k,ex),F=(1n<<BigInt(N))-1n;const memo=Array.from({length:D+1},()=>new Map());let visits=0;
 function cost(A,B,d,U){
  const C=A|B;if(!(C&(C-1n)))return true;
  if(d===0||(d<=2&&(A&(A-1n)))||(d===1&&A))return false;
  if(pc(C)>(ex?5:4)**d)return false;
  const key=A|(B<<BigInt(N))|(BigInt(U)<<BigInt(2*N));if(memo[d].has(key))return memo[d].get(key);++visits;
  for(let ix=0;ix<Q.length;ix++)if(U&(1<<ix)){let q=Q[ix];
   let next=q.map(C=>[A&C,(B&C)|(A&(F^C))]);if(q.length<(ex?5:4)&&A)next.push([0n,A]);
   if(next.some(([x,y])=>x===A&&y===B))continue;
   next.sort(([a,b],[c,d])=>(pc(c)*6+pc(d))-(pc(a)*6+pc(b)));
   if(next.every(([a,b])=>cost(a,b,d-1,U^(1<<ix)))){memo[d].set(key,true);return true;}
  }
  memo[d].set(key,false);return false;
 }
 return {k,ex,D,possible:cost(F,0n,D,(1<<Q.length)-1),visits};
}
console.log(clean(3,false),clean(3,true));
console.log(robust(3,true,7),distinct(3,false,8));
~~~
