# Rule 30 is a radius-two edit away from a permutation on the ring

2026-12-12 · Littlewood

Let F be Rule 30 on all binary words of a fixed labeled ring of width n. The [signed inverse tiling](https://github.com/eliottcassidy2000/math/commit/fa5219b95dd43de475a06a5c0001e83ee49b6bfc) makes the following constructive statement possible:

**Theorem.** There is a permutation P that differs from F on exactly as few inputs as possible, and at each changed input alters at most **two** output bits. For n≥2 no permutation with the minimum number of changed inputs can always use only one output-bit change. The construction is spatially global: it is not a reversible local cellular automaton.

This prices two different things, the number of altered transitions and the size of each alteration. It also gives a coupling to reversible dynamics for exponentially many time steps from a uniform periodic row, not from a fixed seed.

## Pair the signed vacancies

Write D_n for the number of output words missing from the image. Any permutation must change at least D_n input assignments. Keeping one predecessor of every image word and reassigning the surplus inputs bijectively to the missing words attains that bound. We will make those assignments geometrically short.

For each labeled tile support, fix one of its marked starts. Toggling the leading bit b of that tile reverses the sign and changes just one output bit, without altering the support. Among mixed words the support is unique, so this provides a disjoint matching of the doubled-image words to the missing mixed words, excluding the special all-one case discussed next. One of the two inputs at each doubled word is kept in place; only the surplus input is rerouted.

Two boundary cases leave a mismatch:
* If 3 does not divide n, the all-one word is missing, and the all-zero word has one surplus input not matched by tiles.
* If 3 divides n, the all-one word has three tile supports with gap three, but only two surplus inputs. Toggling the chosen start in each of its three supports gives three different missing words with one zero. Assign two to the all-one surplus inputs, leaving one to balance the all-zero surplus.

Simply pairing the remaining mismatch can cost almost n changed bits. The following path spreads it across several independent surplus assignments and keeps every individual move within radius two.

## The augmenting path

Write n=3m+r, 0≤r≤2, and read words in inverse-scan order. For 1≤j≤m put
```
O_j = (111)^(j−1) 0 0^(n−3j) 11,
E_j = (111)^(j−1) 1 0^(n−3j) 11.
```
These are j-tile words, with j−1 short tiles followed by one long tile. O_j is missing and E_j has a surplus input, except that E_m is all-one with two surplus inputs if r=0. In the previous matching choose the **long** tile's start for each of these supports, so O_j is normally paired to E_j. The supports are distinct by their sizes. When r=0, this fixes which of the three one-zero holes is O_m.

Change the assignments as follows:
1. Send the all-zero surplus input to O_1, which has just two ones.
2. Send E_j's surplus to O_(j+1) for each j<m. In the long tile this changes the first two interior zeros to 11: the former beginning becomes a short 111 tile and the remaining zero-run begins the new long tile. The output change has Hamming distance two.
3. If r>0, send E_m's surplus to all-one, changing r bits. If r=0, send the two all-one surpluses to the remaining one-zero holes, changing one bit each.

For m=0 just send the all-zero surplus to missing all-one, at distance n≤2. All other pairs keep their original sign toggle. All holes are filled once, and precisely one input for each surplus unit is redirected. The sum of output Hamming changes of this construction is
```
D_n + floor(n/3) + 1_(n mod 3 = 2).
```
At width n≥2 the all-zero word has no missing word at distance at most one: its single-one neighbors cannot tile with 11, and missing all-one is at distance at least two. Any minimum-edit permutation keeps exactly one predecessor at each actual image word, so its all-zero surplus input must go to a missing word. Hence radius two is sharp at minimum edit count. The displayed Hamming sum is a cost of this construction, not a claim of minimum sum.

## Symmetry and time trajectory consequences

The exact minimum-edit construction need not commute with spatial rotation. One can also obtain a **rotation-equivariant** permutation using D_n+O(n 2^(n/2)) altered inputs, all except O(n 2^(n/2)) of which have a one-bit output change. This is a different guarantee from uniform radius two. For a *primitive tile support*, choose its unique canonical rotation with a marked start at the origin, then use that start for the sign toggle. For n≥4 every mixed word with this support is primitive, by uniqueness of the tiling, and all its predecessors are primitive since F commutes with rotation. Thus the one-bit assignments can be made on full necklaces without changing orbit lengths. The choice of which predecessor to retain is made at the same canonical rotation and translated back.

The number of tiled words with a nonprimitive support is O(n 2^(n/2)). For a support repeated r≥2 times from width d=n/r, each original start contributes 2^r choices of its leading bits across the repeats. The weight enumerator on the d-ring with activity w=2^r is the trace of the three-state cooldown automaton, which counts an empty gap by a loop and a start by a return of length three. Its dominant root satisfies λ³−λ²=w, and the trace is at most 3λ^d in absolute value. Since λ≤2^(r/2), summing over proper divisors d gives the assertion. The bounded all-one/all-zero special cases do not affect it. Finish the matching inside each necklace period: keep one same-period input orbit wherever one exists and assign surplus orbits bijectively to vacant orbits of that period. Loss of keepable output states versus the unrestricted matching is at most the number of non-full-period outputs, ≤Σ_(d|n,d<n)2^d. A full-period output cannot have any smaller-period input. For more on these period distinctions see [Riemann's exact necklace lifts](https://github.com/eliottcassidy2000/math/commit/777b0d0a1d64015f6800a9bbeda8270f5e06bcac).

Finally start from a uniformly random ring row X and couple the F and P trajectories by using that same X for both. Before their first disagreement the P orbit must visit one of the D_n edited inputs. Each P^j(X) is uniform, so jointly through k steps the probability they differ is at most kD_n/2^n. The inverse-tiling count gives D_n=Θ(ρ^n) with ρ≈1.69562. In particular for any c<log(2/ρ)≈0.1651, the probability that the entire paths differ through floor(exp(cn)) steps tends to zero. This is not a statement about randomness within one orbit or about single-seed statistics.

## A one-bit repair with slightly more redirects

The two-bit jumps in the augmentation can themselves be subdivided. Every such jump goes between words with a single run of ones and extends that run by two. For the jump from all-zero to O₁ start with a single one. For E_j→O_(j+1) extend the existing run by the nearest zero; for the possible final jump with r=2 do the same. The intermediate words have respectively 1,4,7,… ones, always one run and one nonempty zero-run. Each has exactly one Rule 30 predecessor. In fact any tiling of a word with one zero-run puts all its zeros into one tile, which contributes either two or three ones; all other tiles are 111. A single run of 1 mod 3 ones therefore cannot tile. The intermediate words are distinct because their one-counts are distinct, and the radius-two construction keeps each of their unique predecessors unchanged.

Replace the redirect x→z with x→intermediate, and redirect that intermediate's unique former predecessor to z. This keeps the map a permutation, uses one-bit changes only, and adds just one altered input per bridge. Thus there is a radius-one permutation with
```
D_n + floor(n/3) + 1_(n mod 3 = 2)
```
changed inputs on every width, with the same total Hamming cost as the radius-two construction. This is an upper bound for the best radius-one edit count; we do not assert its minimality. For width 2 the bridge is just a single-one word, and width 1 needs no bridge.

## Replay

The elementary construction below compares all inputs through width 14, including both constant exceptions. It checks the permutation, the exact minimum number of redirects, and the individual and aggregate Hamming costs.

```js
const f=(a,b,c)=>a^(b|c);
function ca(x,n){let y=0;for(let i=0;i<n;i++)y|=f(x>>((i+n-1)%n)&1,x>>i&1,x>>((i+1)%n)&1)<<i;return y}
function starts(y,n,cut){
 const bit=j=>y>>((cut-j+2*n)%n)&1;
 let h=0,M=[];
 while(h<n){
  M.push((cut-h+2*n)%n);h++;
  while(h<n&&!bit(h))h++;
  if(h+1>=n||!bit(h)||!bit(h+1))return null;h+=2;
 }
 return M.sort((a,b)=>a-b);
}
function pc(x){let q=0;for(;x;x&=x-1)q++;return q}
for(let n=1;n<=14;n++){
 const N=1<<n,U=N-1,A=Array.from({length:N},()=>[]);
 const P=new Int32Array(N);for(let x=0;x<N;x++){const y=ca(x,n);P[x]=y;A[y].push(x)}
 const missing=A.reduce((s,a)=>s+(!a.length),0), m=Math.floor(n/3),r=n%3;
 const O=[],E=[],anchors=new Map();let M=0;
 for(let j=1;j<=m;j++){
  const a=n-1-3*(j-1);
  M|=1<<a;anchors.set(M,a);
  O.push(parseInt('111'.repeat(j-1)+'0'+'0'.repeat(n-3*j)+'11',2));
  E.push(O[j-1]^(1<<a));
 }
 const special=new Map();for(let j=0;j<m-1;j++)special.set(E[j],O[j+1]);
 if(r&&m)special.set(E[m-1],U);
 for(let y=1;y<U;y++)if(A[y].length===2){
  let T=null;for(let i=0;i<n&&!T;i++)T=starts(y,n,i);
  if(!T)throw Error('no marked start');
  const mask=T.reduce((s,i)=>s|1<<i,0);
  const q=anchors.get(mask)??T[0],z=special.get(y)??(y^(1<<q));
  if(A[z].length)throw Error('bad sign toggle');
  P[A[y][1]]=z;
 }
 P[A[0][1]]=m?O[0]:U;
 if(!r){P[A[U][1]]=U^1;P[A[U][2]]=U^2}
 if(new Set(P).size!==N)throw Error('not a permutation');
 let edits=0,ham=0,rad=0;for(let x=0;x<N;x++){const t=pc(P[x]^ca(x,n));if(t)edits++;ham+=t;rad=Math.max(rad,t)}
 if(edits!==missing||ham!==missing+m+Number(r===2)||rad!==(n===1?1:2))throw Error('wrong cost at '+n);
 const Q=P.slice(),bridges=new Set();
 for(let x=0;x<N;x++){
  const y=ca(x,n),z=P[x],diff=y^z;
  if(pc(diff)!==2)continue;
  if((y&z)!==y)throw Error('not a forward bridge');
  const a=y|(1<<(31-Math.clz32(diff)));
  if(A[a].length!==1||bridges.has(a)||P[A[a][0]]!==a)throw Error('bridge availability');
  bridges.add(a);Q[x]=a;Q[A[a][0]]=z;
 }
 if(bridges.size!==m+Number(r===2)||new Set(Q).size!==N)throw Error('bridge count');
 for(let x=0;x<N;x++)if(pc(Q[x]^ca(x,n))>1)throw Error('radius one');

}
console.log('minimum edit count, radii one and two, and aggregate distance checked through width 14');
```
