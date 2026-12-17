# The four thirteen-site shapes all need guard modulus 43#

The [four 6/12-gap shapes](https://github.com/eliottcassidy2000/math/blob/14a62dcf00767d55e19f38611b555d0c1a489af6/research/fermat-gilbreath-thirteen-site-exclusion-through-thirty-five-trillion.md) have distinct [wheel-probability trajectories](https://github.com/eliottcassidy2000/math/blob/6e4e151f0e9400ed16f65e39a963449192557972/research/fermat-gilbreath-thirteen-site-guard-tail-reverses-at-1427.md). Nevertheless all four have the **same global minimum congruence modulus**: 43# = **13,082,761,331,670,030**, including the odd-start mark mod 2. All four also require at least **13 odd guard primes**, even if minimizing only the number of primes and permitting arbitrarily large ones. Reflection transfers the two explicit results to the other two shapes.

A guard progression chooses at most one residue per prime, avoiding divisibility at all marked sites and covering every unmarked even offset. Odd offsets are guarded by parity. At any prime ≥53 every pair of even offsets within the span 96 is distinct modulo that prime. Thus a large prime can guard any single deficit site but no two: once the small-prime choices are fixed, the optimal large-prime repair for deficit k uses the k smallest primes ≥53. This accounts for all larger prime sets, not a finite search cutoff.

The exact search branches between using a payoff mask and skipping its prime for 3≤p≤47. Within each stage, a cheaper way to attain the same set of holes dominates the more expensive way. For pruning, pretend every future small prime pays out its maximum possible number of holes regardless of overlap. That scalar recurrence is a lower bound; all actual transitions still use exact masks. The search is priced once in integers under multiplication and once in prime counts under addition. It returns explicit witnesses and checks their divisibility and nondivisibility. In increasing prime order through 43, optimal product witnesses include
```
1,2,3,5,2,9,5,7,1,13,5,23,3,35
1,1,2,6,7,3,3,1,6,6,15,3,6,40
```
for the outer and middle templates printed below. The first feasible complete wheel does give the least product here, but that does not follow from its being first feasible.

For starts beyond the guard primes, every skip is composite on these progressions. The marked affine forms are admissible, since selected prime classes avoid zero at all marks and unselected places inherit the original admissibility. Dickson's conjecture would therefore furnish infinitely many consecutive-prime realizations on these progressions. The computation furnishes no actual thirteen-site start and no general Gilbreath bound.

```js
console.log((()=>{
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96]];
const primes=[];for(let p=2;p<=250;p++)if(primes.every(q=>p%q))primes.push(p);
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
function optimize(L,unitCost){
 const H=Array.from({length:47},(_,i)=>2+2*i).filter(x=>!L.includes(x));
 const U=primes.filter(p=>p>=3&&p<53).map(p=>{
  const D=new Map();
  for(let r=0;r<p;r++)if(L.every(x=>(x+r)%p)){
   let b=0n;H.forEach((x,i)=>{if((x+r)%p===0)b|=1n<<BigInt(i);});
   if(b)D.set(b,r);
  }
  return {p,D,h:Math.max(0,...[...D.keys()].map(pop))};
 }).sort((a,b)=>b.h-a.h||a.p-b.p);
 const large=primes.filter(p=>p>=53).slice(0,36);
 const cost=p=>unitCost?1n:BigInt(p), combine=(a,b)=>unitCost?a+b:a*b;
 const one=unitCost?0n:1n, B=[one], INF=10n**80n;
 for(let p of large)B.push(combine(B.at(-1),cost(p)));
 let best=primes.filter(p=>p<=43).reduce((a,p)=>combine(a,cost(p)),one);
 let word=null,calls=0;
 const n=U.length, C=[], S=Array.from({length:n},()=>new Map());
 C[n]=Array.from({length:37},(_,k)=>B[k]??INF);
 for(let i=n-1;i>=0;i--)C[i]=C[i+1].map((old,k)=>{
   let e=combine(cost(U[i].p),C[i+1][Math.max(0,k-U[i].h)]);return e<old?e:old;
 });
 function search(i,m,c,W){
   calls++;const k=pop(m);if(combine(c,C[i][k])>best)return;
   if(i===n){if(k>=B.length)return;best=combine(c,B[k]);
    word=[...W,...H.filter((_,j)=>m&(1n<<BigInt(j))).map((x,j)=>[large[j],(large[j]-x%large[j])%large[j]])];return;
   }
   if((S[i].get(m)??INF)<=c)return;S[i].set(m,c);
   const {p,D}=U[i];
   for(const [b,r] of D)if(b&m)search(i+1,m&~b,combine(c,cost(p)),[...W,[p,r]]);
   search(i+1,m,c,W);
 }
 search(0,(1n<<36n)-1n,cost(2),[[2,1]]);
 if(!word||L.some(x=>word.some(([p,r])=>(x+r)%p===0))||H.some(x=>!word.some(([p,r])=>(x+r)%p===0)))throw Error("bad witness");
 return {best:String(best),word,calls};
}
return T.map(L=>[optimize(L,false),optimize(L,true)]);
})());
```
