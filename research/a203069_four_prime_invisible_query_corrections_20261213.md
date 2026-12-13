# A203069: the four-prime correction to invisible queries

**Status:** exact finite correction table and unconditional asymptotic remainder. This extends [the prime-query inverse and third-order counts](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md), not a prime-tuple infinitude claim.

For the greedy permutation A203069, let H(Y) count odd primes at most Y never tested and let U(Y) count all untested odd sums in [3,Y]. As in the earlier note, write P_g for prime pairs of gap g, and T_(a,b) for prime triples with consecutive offsets a,b. Here consecutive offsets refer to the listed tuple; the primes need not be consecutive among all primes. Write Q_(a,b,c)(Y) for primes p,p+a,p+a+b,p+a+b+c with p≤Y, again allowing other primes in between. The new expansions are

    H = P_6 − T_(2,4) − T_(4,2) − T_(6,6)
          + Q_(4,2,6) + Q_(6,2,4) + Q_(6,4,2) + Q_(6,6,6)
          + O(Y/log^5 Y),

    U = π(Y) − P_4 − P_6 + T_(4,2) + T_(6,4) + T_(6,6)
          − Q_(2,4,6) − Q_(2,4,8) − Q_(4,2,6) − Q_(6,4,2)
          − Q_(6,6,4) − Q_(6,6,6)
          + O(Y/log^5 Y).

For instance the gap word (6,2,4) restores one *prime* to the invisible inventory relative to its lower-order contributions, but does not change the total number of invisible sums. The distinction comes from which sums the greedy rule tests, not only from its displacement.

## Local test and truncation

A local feed is a finite set S of blocked odd sums, with the walk synchronized into natural order before their range. Compute the two untested-sum counts f(S) in that feed; extra tested natural-order tails do not contribute. Use the subset-inclusion coefficient of the full four-blocker support:
 
    c(S) = sum_{A subset S} (−1)^(|S|−|A|) f(A).

This is not the raw count on a four-prime block. It removes every pair, triple, and singleton term already paid for. Two subfeeds separated by more than 128 sum units reset before seeing each other, so c vanishes on split supports. For subfeeds of at most four blockers used in the replay, the exact verification below checks the reset and lookahead individually. For actual prime feeds, the inherited sharp eight-position bound confines all tested sums at step n to [2n−17,2n+15]. Between prime clusters with gap >128 there is therefore a run of more than forty consecutive steps in which no query is blocked. During that run the rule takes the first missing rank of each parity: within ten steps, any earlier overshoots (at most eight positions) are below the current position, and the insertion counts in each parity restore the natural frontier. This separates the clusters without assuming a theorem about the occurrence of any finite prime pattern.

Up to four blockers it suffices to check gaps 2,4,…,128. Discard patterns occupying all three residues modulo 3: an actual prime tuple of that pattern must include 3 and affects the answer only by O(1). The replay checks **144,228** admissible four-blocker gap triples; the only nonzero connected corrections, in order (H,U), are

    (2,4,6):(0,−1); (2,4,8):(0,−1); (4,2,6):(1,−1);
    (6,2,4):(1,0);  (6,4,2):(1,−1); (6,6,4):(0,−1); (6,6,6):(1,−1).

Every prime in a linked cluster of five or more primes belongs to a consecutive five-prime tuple of diameter at most 512. Moreover the number of potentially affected odd sums in such a cluster is O(1) times its prime count, using the fixed linkage radius and the reset. There are only finitely many five-tuple offset patterns, and the [Selberg-sieve upper bound, Green and Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5) gives O(Y/log^5 Y) for each permissible pattern; inadmissible ones contribute O(1). Lower-order and four-tuple terms inside these larger clusters are bounded by the same error, since each bounded offset pattern can be anchored in only constantly many ways per prime. The bounded edges of [3,Y] change the counts by O(1); an intersected long cluster can instead be included in the five-tuple error. This proves the displayed expansion without an asymptotic lower bound for any prime tuple.

## Replay

The code translates the first blocked sum to zero in a synchronized chart; the even offsets are differences of odd sums. The accepted-address left pointer on each parity advances only past used sites. The script evaluates every subset, including those whose consecutive gaps become longer; it checks that all selected addresses are in the natural frontier at exit with no query reaching the next possible cluster.

```js
const cap=64;
function profile(A){
 const m=A.at(-1)??0, end=(m>>1)+42;
 const U=new Uint8Array(end+70), t=new Uint8Array(2*end+80), B=new Uint8Array(2*end+80);
 for(const q of A)B[q]=1;
 let prev=-1, low=[0,1];
 for(let i=0;i<=end;i++){
   let k=i&1;
   for(let y=low[k];;y+=2){
     if(U[y])continue;
     const z=prev+y+1;t[z]=1;
     if(z>=m+128)throw Error('lookahead');
     if(!B[z]){U[y]=1;prev=y;break;}
   }
   while(U[low[k]])low[k]+=2;
 }
 if(prev!==end||low[0]!==end+2-(end&1)||low[1]!==end+1+(end&1))throw Error("frontier");
 let h=0,u=0;
 for(const b of A)h+=1-t[b];
 for(let s=0;s<=2*end;s+=2)u+=1-t[s];
 return [h,u];
}
const memo=new Map();
function get(A) {
 const a0=A[0]??0,P=A.map(a=>a-a0),s=P.join(",");if(!memo.has(s))memo.set(s,profile(P));return memo.get(s);
}
let rows=[],patt=0;
for(let i=2;i<=2*cap;i+=2)for(let j=2;j<=2*cap;j+=2)for(let k=2;k<=2*cap;k+=2){
 const a=[0,i,i+j,i+j+k];if(new Set(a.map(v=>v%3)).size===3)continue;
 const G=get(a);let h=G[0],u=G[1],sum=0;
 for(let i=1;i<15;i++){
   const b=a.filter((_,k)=>i>>k&1), z=get(b), s=b.length%2?-1:1;
   h+=s*z[0];u+=s*z[1];
 }
 patt++;
 if(h||u)rows.push([i,j,k,h,u]);
}
const expected=[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],[6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]];
if(patt!==144228 || JSON.stringify(rows)!==JSON.stringify(expected))throw Error(JSON.stringify(rows));
console.log({patt,rows,memo:memo.size});
```
