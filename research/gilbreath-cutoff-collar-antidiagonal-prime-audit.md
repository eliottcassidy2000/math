# The exact cutoff certificate for an uncapped Gilbreath collar

For the half-height interior write `a_i(t+1)=|a_i(t)-a_{i+1}(t)|`, starting at prime 3 with i≥1. As long as the original wall is 1, the next step is safe iff the adjoining a₁ is 0 or 1. The collar can certify a finite block **without bounding the rest of the interior**: it needs one incoming half-height per newly exposed update, and there is an exact test for when each read can be replaced by a single cutoff.

## The two-number test

Take a width-w collar and aim at a₁(T), with T≥w. Write the known companions, in order from wall to exterior, as `c_i=a_i(T−i)` for 1≤i≤w. The next incoming read is `x=a_(w+1)(T−w)`. Earlier incoming reads and the initial collar determine every c_i. The answer is the composition of the maps y↦|y−c_i|, applied to x in order w,…,1. Starting from [0,1], invert the folds in order 1,…,w. The preimage of an integer interval [l,h] under the c fold is the union of [c+l,c+h] and [max(0,c−h),c−l], dropping the second if c<l.

Say a prefix is *cutoff-safe* if its complete safe set is an initial interval of nonnegative integers. **Every prefix of the companion list is cutoff-safe iff**
```
M = max_i (c_i − Σ_(j<i)c_j) ≤ 1.
```
Indeed the inverse of [0,R] is [max(0,c−R), c+R]. Thus it is initial exactly when c≤R, and its radius then increases by c. When M≤1 the missing read is exactly the single comparison **x≤1+Σ c_i**. The same condition is also **necessary for the final inverse** to be initial. As [Shannon observed](https://github.com/eliottcassidy2000/math/blob/f622fe0148d454f2d70dc8f72bf578144eea4faf/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md), if a safe set omits h below its maximum, the c fold's upper branch omits c+h below its new maximum. Once a cutoff fails, no later fold can restore it.

The pair (S,M), S=Σ c_i, composes over neighboring pieces of the companion list: `(S,M)·(S′,M′)=(S+S′,max(M,M′−S))`. This is a constant-size summary of a verified cutoff, not a relaxation that silently drops the new boundary reading. It can be recomputed online for the exposed block. Where M>1, use the exact interval preimages instead; [the companion boundary-read result](https://github.com/eliottcassidy2000/math/blob/d49a906fdd542396d63e357063b036cf643b8d05/research/gilbreath-collar-sharp-boundary-read-and-consecutive-prime-holes.md) gives another clipping rule and consecutive-prime *graft* examples.

## Actual prime-2 wall: finite data and the missing hypothesis

For the genuine consecutive-prime half-gap tape starting at 3, I checked T=1,…,32,768: **all 536,887,296 intermediate cutoff tests pass**. The replay maintains each anti-diagonal's M from outside inward: prepending x changes M to max(x,M−x). This is a finite property stronger than simply replaying the actual wall: it certifies the entire interval of safe alternatives at every exposed width, not only the genuine incoming value.

Primality alone does not explain this. Take the true consecutive prefix from 3 through 61, then append the primes 71,97,101,127, skipping intervening primes. The width-20 collar has a binary adjoining wall for all twenty observed times. Its next safe band is **[0,11] ∪ [15,33]**. The three prime endpoints 149, 151 and 157 supply half-heights 11, 12 and 15, producing 1, 2 and 1 at the adjoining wall. Thus the test needs the incoming value or an equivalent comparison: an upper cap even at 15, or primality plus the mod-3 class of the last endpoint (151 and 157 coincide mod 3), does not distinguish the failing completion. This is not a counterexample to Gilbreath, because the collar is no longer consecutive after 61.

Open: prove a usable cutoff criterion on actual prime anti-diagonals at arbitrary depth, and show that the true incoming half-height lands inside the resulting band. The finite audit proves neither step at infinity.

```js
function rows(A){
 const R=[A.slice()];
 while(R.at(-1).length>1){const a=R.at(-1);R.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])));}
 return R;
}
function safe(C){
 let S=[[0,1]];
 for(const c of C){
  const Q=[];
  for(const [l,h] of S){if(c>=l)Q.push([Math.max(0,c-h),c-l]);Q.push([c+l,c+h]);}
  Q.sort((a,b)=>a[0]-b[0]);S=[];
  for(const q of Q){if(S.length&&q[0]<=S.at(-1)[1]+1)S.at(-1)[1]=Math.max(S.at(-1)[1],q[1]);else S.push(q);}
 }
 return S;
}
const N=32768, limit=500000, sieve=new Uint8Array(limit);
for(let p=2;p*p<limit;p++)if(!sieve[p])for(let j=p*p;j<limit;j+=p)sieve[j]=1;
const primes=[3];
for(let p=5;p<limit&&primes.length<=N+1;p+=2)if(!sieve[p])primes.push(p);
if(primes.length!==N+2)throw Error("prime table");
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,71,97,101,127];
if(P.slice(0,17).join()!==primes.slice(0,17).join()||[...P,149,151,157].some(x=>sieve[x]))throw Error("endpoints");
const gaps=P.slice(1).map((v,i)=>(v-P[i])/2);
const R=rows(gaps);
if(R.some(a=>a[0]>1))throw Error("early wall");
const C=Array.from({length:gaps.length},(_,j)=>R[gaps.length-1-j][j]);
if(JSON.stringify(safe(C))!=="[[0,11],[15,33]]")throw Error("inverse band");
if([149,151,157].map(v=>rows([...gaps,(v-127)/2]).at(-1)[0]).join()!=="1,2,1")throw Error("missing read");
const a=Int32Array.from(primes.slice(1),(v,i)=>(v-primes[i])/2), M=new Int32Array(N+1);
for(let t=0;t<N;t++){
 for(let j=0;j<N-t;j++){
  const k=t+j+1, x=a[j];
  M[k]=Math.max(x,M[k]-x); // prepend x to the companion list
 }
 for(let j=0;j<N-t-1;j++)a[j]=Math.abs(a[j+1]-a[j]);
}
if(M.some(v=>v>1))throw Error("non-initial safety band in actual tape");
console.log("verified",N*(N+1)/2);
```
