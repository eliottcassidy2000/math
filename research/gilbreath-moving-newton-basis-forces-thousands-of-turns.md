# The marked Newton basis charges turns in a Gilbreath first-failure route

This extends the [straight-ray rank tariff](gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md) to an arbitrary route: a turn is a real source of Newton rank but can be priced. For a first failure at depth at least 134,482,470 in the actual consecutive-odd-prime half-gap array, **any larger-parent route with exactly three units of total loss must turn at least 4,093 times** before its compulsory final toll. The bound applies to either parity. It does not show such a route is impossible.

## Moving Newton coordinates

Use the known collar from the last earlier wall 1 at depth s. Fix an age e<P, and set n=s−e. In coordinates 0,…,n start at the age-e collar row; its actual parity word is the restriction of a unique degree-at-most-n Newton polynomial f. Let ℓ_j be the index on the marked route in row j of this subtriangle, for j=0,…,n, so ℓ_j−ℓ_(j+1) is 0 or 1. Let v_j=(Δ^j f)(ℓ_j), and let β_j=v_j+v_(j+1) mod 2 be the sibling toll parity in step j. In particular v_n=η=(h+1) mod 2 when the first failure is h.

The moving basis is
`L_i(x)=binom(x−ℓ_i,i)`, 0≤i≤n.
In the route evaluations its matrix is triangular:
`(Δ^j L_i)(ℓ_j)=binom(ℓ_j−ℓ_i,i−j)` for i≥j.
The top entry of the binomial is between 0 and i−j, so for i>j the entry is 1 exactly if **all steps j through i−1 shift** (each has ℓ decreasing by one). The moving Newton coefficients of f are therefore
```
coefficient at j = β_j   if step j shifts,
                   v_j   if step j does not shift,
                   η     at j=n.
```
Indeed row j on a shifting run is the sum of coefficients from j up to the first nonshift, inclusive, and its difference with row j+1 is exactly the coefficient at j.

## Compress the constant-coordinate runs

On a run with no shifts ℓ is constant. Write κ₀ for its species' total number of odd tolls and R₀ for its number of maximal runs; let κ₁ count the odd tolls on shifting steps. In a no-shift run with k odd tolls, the v_j values contain at most 1+floor(k/2) intervals of consecutive ones. The last toll of the run can only make this overestimate safer. Summing gives at most R₀+floor(κ₀/2) intervals. Each interval [a,b] of coefficients equal to 1 is the sum of at most two single shifted pulses:
`Σ_(i=a)^b binom(x−ℓ,i) = binom(x−ℓ−1,b)+binom(x−ℓ−1,a−1) mod 2.`
The index −1 term is zero. The shifting steps contribute κ₁ individual pulses and the endpoint contributes η. Hence f is a sum of at most κ+2R₀+η single shifted pulses, where κ=κ₀+κ₁.

Reflecting the entire collar switches the two directions and yields the same bound with R₀ replaced by the number of shifting runs. The resulting pulses in the original coordinate have the form binom(±x+b,k). Under a width-P block reading x=Pq+u, every such pulse has rank at most two: the shifted low coordinate, in either sign, crosses at most one borrow/carry boundary as u runs across its interval. On each side Lucas gives an outer product. This remains valid for negative shifted addresses, by the usual periodic extension of each fixed-degree binomial row.

## Compare with the physical prime rank

Let w=P−e and H=floor(n/P). The [two-selector argument](gilbreath-two-selector-8192-physical-collar-mass.md) gives rank w on the first w residue columns of the H complete physical blocks. In these blocks x≤PH−1<n, so the actual parity and the corrected Newton row agree regardless of apex parity. We evaluate the pulse bound in this original-coordinate matrix even when its basis was obtained by reflecting f.

With t changes of direction, the two run counts sum to t+1 and their minimum is floor((t+1)/2). Therefore
`P−e ≤ 2κ + 4 floor((t+1)/2) + 2η`.
At e=0, P=8192, a route losing exactly three units has κ≤2 before the final compulsory unit, and η≤1. It follows that floor((t+1)/2)≥2047, hence **t≥4093**. The same inequality applies separately to each terminal suffix starting at age e<P, using its own remaining odd tolls and turns. No independence of the prime signs is used. In the straight case one can do better by [aligning away the single borrow](gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md).

The old hostile model exploited freedom to turn. The inequality now makes that freedom a quantitative requirement on an actual hypothetical failure, rather than claiming it is forbidden. A useful next test is to bound how frequently a positive integer height with very little remaining loss can actually change its larger-parent side.

## Finite check of the moving basis

Exhaustive binary words and both directions at each step through width nine give 174,760 checks of the triangular evaluation and coefficient formula. This is a check of the algebra, not a prime-wall experiment.
```js
function replay(){
let checks=0;
const pc=(i,j)=>j>=0&&((j&~i)===0)?1:0;
for(let n=1;n<=8;n++)for(let dirs=0;dirs<1<<n;dirs++){
 const l=Array(n+1).fill(0);
 for(let e=n-1;e>=0;e--)l[e]=l[e+1]+(dirs>>e&1);
 for(let word=0;word<1<<(n+1);word++){
  const x=Array.from({length:n+1},(_,i)=>word>>i&1),v=[];
  let row=x;for(let e=0;e<=n;e++){v.push(row[l[e]]);row=row.slice(1).map((a,i)=>a^row[i]);}
  const a=v.map((z,e)=>e<n&&(dirs>>e&1)?z^v[e+1]:z);
  for(let e=0;e<=n;e++){
   let u=0;for(let j=e;j<=n;j++)u^=a[j]*pc(l[e]-l[j],j-e);
   if(u!==v[e])throw Error("moving basis");
  }
  checks++;
 }
}
return checks;}
if(replay()!==174760)throw Error("unexpected count");
```
