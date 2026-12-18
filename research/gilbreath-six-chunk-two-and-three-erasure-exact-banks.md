# The 576-word profile: exact banks for two and three lost prime labels

Use the 62 survivors and the 1,247 uncapped useful prime masks in the [factored six-chunk replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md). Extend the [sharp one-erasure theorem](https://github.com/eliottcassidy2000/math/blob/5816c1c689ae9123040560d8bdb4c191b6c92b90/research/gilbreath-six-chunk-marked-prime-bank-slack.md). Erasing e names means each word must be vetoed by at least e+1 distinct selected prime labels.

| Erasures | Minimum bank size (uncapped) | Least ceiling at that size | Banks at that ceiling |
|---:|---:|---:|---:|
|0|3|19|1|
|1|6|31|1|
|2|9|73|8|
|3|14|149|7|

For two erasures an optimal example is {11,17,19,23,29,31,41,59,73}. For three it is {11,17,19,23,29,31,37,41,47,59,61,73,83,149}. Thus the first two erasure levels extrapolate as +3 primes per added erasure, but the next jump is +5. This is pooled across both shores. It does not cover the separate 10,416-word live-carry bank or prove a Gilbreath wall.

## Search justification

Below a cap, sort masks by decreasing size. For a target K, a discarded mask having at least K already kept supersets can be replaced by an unused kept superset in any solution of size at most K. This is safe even with distinct labels, and is disabled when counting exact banks. Maintain the cumulative coverage bitsets V_h (h vetoes). With k slots left, the sum of the k largest gains on unfinished words is an upper bound for the number of still needed incidences. Also discard candidate j if its gain plus the top k−1 gains cannot reach that number. This last step can overestimate if the top k−1 includes j, never underestimate.

Branch on one unfinished word. A completion must add its unmet number q of distinct candidates that cover it. In the chosen candidate ordering, assign any completion to the first of those names that it uses. Branch on that name and forbid the earlier candidates for this branch; names too late to leave q−1 later choices cannot be first. This partitions completions, so the same traversal counts labeled banks without duplication. At the minimal caps this gives eight and seven. For the two uncapped lower bounds the traversals visit 678 states at (demand,budget)=(3,8) and 143,873 at (4,13).

## Reproducible check

Run the factor-generation prefix of the [factored six-chunk replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md) up to but not including `function solve`. Then run:
```js

function find(map,D,K,cap=Infinity,census=false){
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n},FULL=(1n<<62n)-1n;
 let A=map.filter(([p])=>p<=cap).map(([p,m])=>[p,BigInt(m),pop(BigInt(m))]).sort((a,b)=>b[2]-a[2]||a[0]-b[0]);
 const keep=[];for(const z of A){if(keep.filter(v=>(v[1]&z[1])===z[1]).length<K)keep.push(z)}if(!census)A=keep;
 const bin=Array.from({length:62},(_,i)=>1n<<BigInt(i)); const by=bin.map(v=>A.map((z,j)=>z[1]&v?j:-1).filter(j=>j>=0));
 const ax=A.map((_,i)=>1n<<BigInt(i));
 let nodes=0;const hit=[];
 function go(V,dead,S){
  nodes++;
  const missing=FULL^V[D-1];if(!missing){const bank=S.map(j=>A[j][0]).sort((a,b)=>a-b);if(!census)return bank;hit.push(bank);return null;}const k=K-S.length;if(!k)return null;
  const need=V.reduce((s,v)=>s+pop(FULL^v),0);
  let C=A.map((z,j)=>(dead&ax[j])?null: [j,pop(z[1]&missing)]).filter(z=>z&&z[1]).sort((a,b)=>b[1]-a[1]);
  if(C.slice(0,k).reduce((s,z)=>s+z[1],0)<need)return null;
  const w=C.slice(0,k-1).reduce((s,z)=>s+z[1],0);
  C=C.filter(z=>z[1]+w>=need);
  let live=0n;for(const [j] of C)live|=ax[j];
  let best,bestScore=Infinity;for(let t=0;t<62;t++){
    if(!(missing&bin[t]))continue;
    let q=0;for(const B of V)if(!(B&bin[t]))q++;
    const opts=by[t].filter(j=>live&ax[j]);if(opts.length<q)return null;
    const score=opts.length-q;
    if(score<bestScore){bestScore=score;best=[opts,q]} }
  const choices=best[0].sort((i,j)=>A[j][2]-A[i][2]);let ex=0n;
  for(let l=0;l<=choices.length-best[1];l++){
   const j=choices[l],m=A[j][1], R=[V[0]|m];for(let h=1;h<D;h++)R.push(V[h]|(V[h-1]&m));
   ex|=ax[j];let ans=go(R,dead|ex,[...S,j]);if(ans)return ans;
  }
  return null;
 }
 const ans=go(Array(D).fill(0n),0n,[]);
 return {ans,nodes,len:A.length,hit};
}
const M=[...maps[0]].map(([p,m])=>[p,String(m)]);
function check(v){if(!v)throw Error("certificate mismatch");}
check(find(M,3,8).ans===null && find(M,4,13).ans===null);
check(find(M,3,9,72).ans===null && find(M,4,14,148).ans===null);
check(find(M,3,9,73,true).hit.length===8 && find(M,4,14,149,true).hit.length===7);
for(const [d,k,cap] of [[3,9,73],[4,14,149]]) check(find(M,d,k,cap).ans.length===k);
```

Three archive lenses: [Golay torus thinning](https://github.com/eliottcassidy2000/math/commit/1da9c5b61cbd17d6a1ea66a7c41a78084631dcba) separates an optimal carrier from the full bank; [marked nilpotent rank filtration](https://github.com/eliottcassidy2000/math/commit/66160e3b0e1243642d5ac371da13f32b4da96459) motivates keeping the whole layer chain rather than just covered/uncovered; [Chan–Pak's deletion diagnostics](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970) motivate distinguishing a permissible local removal from a certified global bound.

## Simultaneous named shores: exact bank size ten

Requiring each word to admit a pair of *different* primes, one vetoing its left shore and the other its right, needs exactly **10** uncapped. The least ceiling is **157**, and four banks attain it at that size. One is {11,17,19,23,29,43,47,59,73,157}. The other three are {17,19,23,29,31,37,43,47,73,157}, {11,17,19,23,29,47,59,73,101,157}, and {17,19,23,29,31,43,47,59,73,157}.

For each word this condition is equivalent to three incidence requirements: hit each named shore once and the pooled row twice. If each side offers at least one selected prime and the union has at least two, choose distinct representatives; the converse is immediate. For a lower bound, the same branch search with two disjoint 62-bit shore registers, both at demand one, already excludes every 9-bank (20,596 nodes). For the ceiling, right shore at word 60150691259 has no useful prime below 157, independently of bank size. The upper examples meet the mixed demands.

To reproduce the mixed search, concatenate left/right/pooled masks in that order in a 186-bit integer, using the original named maps. In the search set `FULL=(1n<<186n)-1n` and replace both row counts 62 by 186. Use two target masks: T[0]=FULL and T[1]=FULL^((1n<<124n)-1n). Replace the missing-mask line by the union of `T[h]&~V[h]` over h, the incidence need by the sum of its popcounts across h, and each branch's demand q by the number of those residual layers containing the chosen bit. The branch and gain arguments are unchanged. For just the uncapped nine-bank lower bound, concatenate only the two shores (124 bits) and use ordinary demand one. Disabling dominance for the mixed census at cap 157 visits 58 states and returns four banks. Distinct-shore certification and erasure survival remain different tests.
