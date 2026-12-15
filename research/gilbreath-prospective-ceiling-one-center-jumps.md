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

## A separate terminal test that does pay for both representatives

For **any** fold word a₁,…,a_m, let S=Σa_j and S_>j=Σ_{t>j}a_t. For an integer target b≥1, the following exact maximal-ceiling statement holds:

    F([0,S+b]) ⊆ [0,b]    iff    a_j ≤ b + S_>j for every j.

If the condition holds, F([0,S+b])=[0,b] and C_b=S+b; thus this is not merely a width certificate, it locates the actual surviving interval. For an input z≥0 use F_a(z)≤max(z−a,a) and iterate:

    F(z) ≤ max(z−S, max_j(a_j−S_>j)).

This proves sufficiency. For necessity use one explicitly marked input z_j=Σ_{i<j}a_i. It takes the full right branch at every earlier fold, arrives at zero immediately before j, reaches a_j at that fold, and cannot lose more than S_>j afterwards. If a_j>b+S_>j then F(z_j)>b even though z_j≤S+b. No test of every input in the interval is needed. Finally z=S,S+1,…,S+b take only right branches and give 0,1,…,b. The next input S+b+1 reaches b+1, forcing width b+1 because zero is already present. This proves the ceiling statement. It also shows why the condition is more than just the prime prefix having apex one.

For b=1 this yields a real (conditional) route to the prime apex. If the previous genuine prefix apex is 1, the next apex is |1−2F(g)| with g the actual next half-gap and F the full even right-edge fold word excluding the prime-2 wall. Under the suffix inequalities, and g≤S+1, F(g) is 0 or 1 and the apex is 1. Both artificial reps g=0,1 pass as well. These are sufficient conditions for Gilbreath induction, not logically necessary for the real next gap; a violating marked z_j may not be the actual g.

**Separate full-depth check through 200,000.** All 17,982 eligible genuine prefixes with an available successor satisfy the suffix inequalities and have the previous apex 1, both artificial reps in {0,1}, and the actual right sibling in {0,1}. Since an input greater than S+1 always follows the all-right branch, the last check also proves g≤S+1 for these prefixes. For the artificial pair, the exact lower endpoint evolves by l↦max(l−a,a−l−1,0); the simpler upper bound Q↦max(Q−a,a−1,0) is precisely the suffix majorant above, clamped at zero. The last nonzero intermediate Q in this finite range occurs at depth 64 (first attained at prefix ending 59,399); these are bounds on finite samples, not primes at all scales.

```js
function apices(N=200000){
 const s=new Uint8Array(N+1),ps=[];for(let p=2;p*p<=N;p++)if(!s[p])for(let j=p*p;j<=N;j+=p)s[j]=1;for(let i=2;i<=N;i++)if(!s[i])ps.push(i);
 const row=new Int32Array(ps.length+1);let passing=0,majorantPassing=0,actualPassing=0,unitPrev=0,last=-1,record=null,lateLocal=0,lateRecord=null;
 for(let i=0;i<ps.length-1;i++){let v=ps[i];for(let j=0;j<=i;j++){const u=row[j];row[j]=v;v=Math.abs(v-u)}if(i<1)continue;
  let lo=0, q=(ps[i+1]-ps[i])/2,z=q,Q=0;
  for(let j=1;j<i;j++){const a=row[j]/2;lo=Math.max(lo-a,a-lo-1,0);z=Math.abs(z-a);Q=Math.max(Q-a,a-1,0);if(lo>0&&j>last){last=j;record=[ps[i],j,i];}if(Q>0&&j>lateLocal){lateLocal=j;lateRecord=[ps[i],j,i];}}
  if(Q<lo)throw Error("budget below true lower endpoint");
  if(lo===0)passing++;if(Q===0)majorantPassing++;if(z<=1)actualPassing++;if(row[i]===1)unitPrev++;
 }
 return {N,eligible:ps.length-2,passing,majorantPassing,actualPassing,unitPrev,last,record,lateLocal,lateRecord};
}
console.log(JSON.stringify(apices(),null,2));
```
