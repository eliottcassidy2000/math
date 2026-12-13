# Seven fourth-order corrections in the A203069 query history

Continue the [pair-and-triple query expansion](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md). Let H(Y) count odd primes up to Y not queried by the greedy permutation A203069, and U(Y) count all odd integers in [3,Y] not queried. Let Q_(a,b,c)(Y) count prime quadruples with consecutive *offsets* a,b,c and starting prime <=Y; other intervening primes do not exclude a tuple. Then, unconditionally, to the earlier right-hand sides for (H,U) add the following terms, now with total error O(Y/log⁵Y):
```
gaps         delta H   delta U
(2,4,6)          0        −1
(2,4,8)          0        −1
(4,2,6)         +1        −1
(6,2,4)         +1         0
(6,4,2)         +1        −1
(6,6,4)          0        −1
(6,6,6)         +1        −1
```
Thus every admissible fourth-order correction to missed primes is positive, and every one to the count of all missed odds is nonpositive. These are coefficients of a cluster expansion, not independent asymptotics or assertions of infinitely many quadruples.

## Decomposition and error

Separate prime clusters across gaps greater than 128, as in the cited proof. At a natural synchronized frontier translate the first blocker to 0; the actual query sums translate by twice the index shift. The displacement/reset certificate (used in the earlier proof) ensures each interval influenced by one cluster ends before the next, apart from the fixed initial boundary. The checked profile functions below explicitly synchronize for every finite cluster of size at most four and finish their finite certificate without querying the next possible blocker. Using a larger cutoff for the replay does not change a profile once the walk is synchronized and no blocker remains.

For a four-site set S, use the Boolean-lattice increment sum_{T⊆S} (−1)^(4−|T|) profile(T). Subsets are translated back to their own first blocker. The profile is additive on pieces separated by more than 128, so a subset crossing such a separation has vanishing mixed increment. This is why the tuple gap bounds in the replay suffice even when a cluster contains other primes. The program checks all 64³ possible adjacent gap triples and finds seven admissible nonzero rows and ten inadmissible nonzero rows. The latter occupy every residue modulo 3 and cannot contribute beyond finitely many initial cases; no prime exceeding 3 and below 5 needs another test for four sites.

As in the original cluster argument, any prime in a cluster of size at least five is covered by a consecutive quintuple of diameter at most 512. The total omitted contribution is O(1) per such prime, because the affected run is the enclosing span plus bounded end collars, and bounded-offset lower-order tuples use each prime only a bounded number of times. The upper-bound sieve for any fixed five shifts gives O(Y/log⁵Y) (see [Green–Tao, estimate (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5)); sum over finitely many offsets, and absorb the endpoint collar when it meets a large cluster into the same tail. No Hardy–Littlewood conjecture is used.

## Reproducer

```js
function profile(A){
 const last=A.at(-1), end=(last>>1)+32;
 const used=new Uint8Array(end+20), seen=new Uint8Array(2*end+40), blocked=new Uint8Array(seen.length);
 for(const s of A)blocked[s]=1;
 let old=-1,hi=0,next=[0,1];
 for(let i=0;i<=end;i++){
  for(let y=next[i&1];;y+=2){
    if(used[y])continue;
    const s=old+y+1;seen[s]=1;hi=Math.max(hi,s);
    if(blocked[s])continue;
    used[y]=1;old=y;
    while(used[next[i&1]])next[i&1]+=2;
    break;
  }
 }
 if(old!==end || used.subarray(end+1).some(Boolean) || hi>=last+128)throw Error("no reset "+A);
 let u=0;for(let s=0;s<=2*end;s+=2)u+=1-seen[s];
 let h=0;for(const s of A)h+=1-seen[s];
 return [h,u];
}
function compute(){
 const cache=new Map([["",[0,0]]]);
 const val=S=>{
  const a=S.map(x=>x-S[0]), k=a.join(",");
  if(cache.has(k))return cache.get(k);
  let c=profile(a);cache.set(k,c);return c;
 };
 const out=[],excluded=[];
 for(let a=2;a<=128;a+=2)for(let b=2;b<=128;b+=2)for(let c=2;c<=128;c+=2){
   const S=[0,a,a+b,a+b+c],isOK=new Set(S.map(x=>x%3)).size<3;
   const z=[0,0];
   for(let m=1;m<16;m++){
     let T=S.filter((_,j)=>(m>>j)&1),[h,u]=val(T),sg=T.length%2?-1:1;
     z[0]+=sg*h;z[1]+=sg*u;
   }
   if(z[0]||z[1])(isOK?out:excluded).push([a,b,c,...z]);
 }
 return {out,excluded};
}
const {out,excluded}=compute();
if(JSON.stringify(out)!=="[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],[6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]]" || excluded.length!==10) throw Error(JSON.stringify({out,excluded}));
console.log({out,excluded});
```
