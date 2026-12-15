# One exact center opens the next prospective Gilbreath interval

[Euler’s two reverse windows](https://github.com/eliottcassidy2000/each-problem/blob/7387ee5d3056b960c8807f1a26eff28d043cae97/gilbreath/prospective-ceiling-reverse-window.md) compute the prospective width-one ceiling for a given prefix. The next-step rule is even simpler: it has a **unique legal center for strict growth**, and the next ceiling, if that center occurs, is already a different width threshold of the old prefix.

Let F be the composition of the folds so far. Let I(c)=F([0,c]∩Z) and C_b=max{c:width I(c)≤b}. These intervals are nested, finite integer intervals. Every fold maps adjacent integers to adjacent integers, so the width increases by at most one when c increases by one. Ultimately F(j)=j−Σa for sufficiently large j, hence C_b is finite and every positive width occurs.

**Width one.** Write I(C₁+1)=[l,l+2]. For the next center a, the new ceiling is

    C₁′ = C₂ if a=l+1, and C₁ otherwise.

The present intervals of width at most one stay so. The only intervals of larger width that can fold to width one have width exactly two, and then the center must be their midpoint. All widths two along a nested prefix have the same interval; their final index is C₂. This proves both cases, including the exact jump size C₂−C₁. Moreover l+1 is one of the two surviving representatives F(0), F(1), namely the nearer endpoint on the side of the first escaped address. Matching the next center decides a specific representative, not merely the fact that one of two possibilities survives.

During a stretch with no jump, one can carry just C₁ and its width-two fringe: update the midpoint x=l+1 by x↦|x−a|. This follows by reflecting or translating [x−1,x+1] at any integer a≠x. The next jump is the first time this carried midpoint would map to zero. A reverse scan is needed only to find the new fringe after a jump, not to test ordinary subsequent centers. This statement does not determine the final apex of either parity representative.

**General width b.** For each d∈{b+1,…,2b} let [l_d,u_d] be the unique old interval of width d, and C_d the last index with that width. It becomes eligible exactly for centers a∈[u_d−b,l_d+b]; this interval forces the center to be strictly interior and both arms to have length at most b. These center ranges are nested as d increases. The new ceiling is C_d for the largest eligible d, or C_b if none exist. This predicts the whole response to all possible next centers with at most b intervals. The old C_b values can be obtained by reversing at most b+1 different width-b windows containing the marked image of zero, using Euler’s component rule.

## First genuine right-edge jump scan

Apply this to the [genuine-prime prospective census](https://github.com/eliottcassidy2000/math/blob/351f6f312fad05c05af4482846b35a7abd77f9aa/research/gilbreath-genuine-prospective-reset-ceilings.md), only at endpoints with 65 even folds available (148,866 endpoints through two million). From depth 64 to 65:

- The ceiling increases at **72,921** endpoints.
- Of the **29** actual next gaps still outside the depth-64 ceiling, 13 encounter the required center. Five jumps are large enough to cover the actual gap, leaving **24** unresolved.
- The largest jump is **21 → 1250** half-gap units at prefix ending 1,246,181, with next center 1. Its actual next half-gap is only 3, so this dramatic prefix improvement does not help the genuine gap there. This separates a jump in scope from a needed certificate.

The replay checks the predicted C₁′ against a full width-one reverse scan at every endpoint. It neither assumes a large prospective interval guarantees a clean parity pair nor uses the next gap to choose the center.

## Archive draws

- [Darby finite automata and the factorial seam](https://github.com/eliottcassidy2000/math/blob/0b48db6c758d6750bd472fc507d35d74293c0088/05-knowledge/results/euler_erdos592_darby_finite_automata_numeric_labels_factorial_seam_20261212.md) keeps the numeric contents of a marked run; here the relevant next center must equal the actual old midpoint, not merely its parity.
- [Centered Christoffel endpoint clocks](https://github.com/eliottcassidy2000/math/blob/0b48db6c758d6750bd472fc507d35d74293c0088/01-canon/theorems/THM-778-centered-christoffel-endpoint-skew-product.md) predict event order from an exact threshold. The ceiling jump likewise has a marked event condition without a forward search over all widths.
- [Near-critical affine Collatz barrier localization](https://github.com/eliottcassidy2000/math/blob/0b48db6c758d6750bd472fc507d35d74293c0088/05-knowledge/results/lagrange_collatz_haar_barrier_time_localization_20261211.md) tracks a first-crossing place as well as the magnitude. Here the unique triggering center and the jump size answer two genuinely different questions.

## Replay (JavaScript)

```js
function census(N=2_000_000){
 const sieve=new Uint8Array(N+1), primes=[], row=new Int32Array(66);
 for(let p=2;p*p<=N;p++)if(!sieve[p])for(let j=p*p;j<=N;j+=p)sieve[j]=1;
 for(let p=2;p<=N;p++)if(!sieve[p])primes.push(p);
 function image(c,m){let l=0,u=c;for(let j=1;j<=m;j++){const a=row[j]/2,x=Math.abs(l-a),y=Math.abs(u-a);l=l<=a&&a<=u?0:Math.min(x,y);u=Math.max(x,y);}return [l,u];}
 const zero=new Int32Array(66);
 function reverse(m,b){zero[0]=0;for(let j=1;j<=m;j++)zero[j]=Math.abs(zero[j-1]-row[j]/2);
 let ans=0;
 for(let l0=Math.max(0,zero[m]-b);l0<=zero[m];l0++){
   let l=l0,u=l0+b;
   for(let j=m;j>=1;j--){const a=row[j]/2,x=zero[j-1];if(l===0){l=Math.max(0,a-u);u=a+u;}else if(x<a){const v=Math.max(0,a-u);u=a-l;l=v;}else{l+=a;u+=a;}}
   if(l!==0)throw Error("marked window lost zero");
   ans=Math.max(ans,u);
 }
 return ans;
 }
 let considered=0,growth=0,miss64=0,miss65=0,missGrowth=0,missResolved=0,maxJump=0,at=[],fringeClasses=[0,0],missing=[];
 for(let i=0;i<primes.length-1;i++){
  let x=primes[i];for(let j=0;j<=Math.min(i,65);j++){const o=row[j];row[j]=x;x=Math.abs(x-o);}
  if(i<66)continue;
  considered++;
  const c=reverse(64,1),[l,u]=image(c+1,64),[b,t]=image(c,64),next=row[65]/2,g=(primes[i+1]-primes[i])/2;
  if(u-l!==2||t-b!==1)throw Error("width");
  const hit=next===l+1, c2=hit?reverse(64,2):c, forward=reverse(65,1);
  if(c2!==forward)throw Error("jump");
  if(hit){growth++;fringeClasses[(next^image(0,64)[0])&1]++;if(c2-c>=maxJump){if(c2-c>maxJump)at=[];maxJump=c2-c;at.push([primes[i],g,c,next,c2]);}}
  if(g>c){miss64++;if(hit)missGrowth++;if(g<=c2)missResolved++; else if(missing.length<5)missing.push([primes[i],g,c,l+1,next,c2]);}
  if(g>c2)miss65++;
 }
 return {considered,growth,miss64,miss65,missGrowth,missResolved,maxJump,at,fringeClasses,missing};
}
console.log(JSON.stringify(census(),null,2));
```
