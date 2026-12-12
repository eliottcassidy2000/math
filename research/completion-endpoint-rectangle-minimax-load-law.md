# The sharp frozen-bank discrepancy for literal endpoint rectangles

**Proved.** In a fixed carousel bank of K roots, let U=2^m/(2m) and suppose K/U→κ>0. An endpoint rectangle chooses any subset of the bank after seeing it, then asks that none of those roots match the shared uniform target exactly up to twisted rotation. Compare the true no-hit probability with the independent binomial phase proxy. Write D(κ) for the least possible asymptotic worst absolute error over fixed banks. Then
```
D(κ) = min_(0≤ρ≤min(κ,1)) max{ e^(−ρ)−1+ρ, B(κ,ρ) },
B(κ,ρ) = max_(0≤t≤ρ) [1−t−exp(−j t−min(t,p))],
j=floor(κ/ρ), p=κ−jρ         (ρ>0),
B(κ,0)=1−e^(−κ).
```
At fixed ρ>0 the optimal design spreads roots as evenly as possible over a ρ fraction of full orbits, with only j or j+1 roots per occupied orbit. This sharpens [Parmenides's positive obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797057583523379) at the literal endpoint. It is not an upper bound for more general rectangles that ask about approximate distances.

## The finite minimax problem is an integer load problem

A full orbit has uniform target mass 1/U. The total mass of all short orbits is o(1): an allowed proper half-period is at most m/3, and the number of words of any given such period is at most 2^(m/3). Uniformly over the selected subsets, the true no-hit probability differs by o(1) from 1−q/U, where q is the number of distinct selected full orbits. The binomial proxy is e^(−n/U)+o(1) uniformly for the n selected root indices, because its independent one-root endpoint-hit probability is 1/U+O(U^(−2)).

Sort the positive full-orbit loads l₁≥⋯≥l_s and write b for the total load on short orbits. For a subset meeting q full orbits, the smallest number of selected indices is q, and the largest is b+l₁+⋯+l_q. For fixed q the signed difference is monotone in that number. Maximizing proxy excess over true probability therefore uses one representative per full orbit and then q=s, since e^(−x)−1+x increases. Maximizing the opposite excess uses all short roots plus all roots from the q heaviest full orbits, and then tries all q, including zero.

For given s, a balanced vector of s positive integer loads with sum K minimizes every top-q sum. Indeed, transferring one unit from a largest to a smallest load when they differ by at least two never increases the sum of the q largest entries: for any candidate q-set its only possible increase is if it contains the recipient but not the donor, and swapping those two already gives at least that increased sum in the old vector. Such transfers terminate, since they strictly decrease the sum of squared loads. If there are short roots, first assign their b indices to any of the s full loads: each new top-q sum is at most the old power of the adversary, b+l₁+⋯+l_q. Balancing then only reduces it further. The first kind of error depends only on s, so this shows that short orbits cannot help. If s=0, the error is 1−e^(−K/U)+o(1).

## Limit and explicit evaluation

For s/U→ρ>0, the balanced loads are floor(K/s) or floor(K/s)+1. Their top-q index count, divided by U, tends uniformly to j t+min(t,p) at q/U→t. As ρ→0 the error tends to 1−e^(−κ) by testing all indices, and the reverse excess is at most that. The formula is continuous at changes of j because p then meets 0 or ρ and the two representations coincide. Compactness gives the lower bound for arbitrary bank sequences and rounding s gives the upper bound. The finite optimal loads can even be realized by distinct roots: for every fixed positive ρ the multiplicities stay bounded as 2m grows. The endpoint ρ=0 is obtained, if needed, by taking s=o(U) with loads bounded by 2m.

On either segment the adversarial objective is concave, with candidates at the endpoints or where its slope vanishes. Thus B is evaluated by clipping log(j+1)/(j+1) to [0,p] and (log j−p)/j to [p,ρ]. The representative-test error increases with ρ while B is nonincreasing, by splitting and balancing loads. In particular:
- At κ=1 the exact least error is (1−log 2)/2≈0.153426. At ρ=1/2 there are two roots per occupied class and the top-load adversary attains that value at t=(log 2)/2. For ρ≤1/2 the value cannot decrease; for 1/2≤ρ≤1−(log 2)/2 the same t remains in the slope-two segment; at larger ρ the representative excess is already larger than this value.
- Full support is optimal once κ≥1+log 3+3/e≈3.20225. At ρ=1 the two excesses first tie when j=3, p=κ−3, and the optimum t=(log 3−p)/3 lies above p. The heavier excess is then (2−log 3+p)/3, reaching e^(−1). Monotonicity in κ and in ρ makes full support optimal thereafter. Below the tie, one can lower the worst error from full support by lowering ρ slightly whenever full support is available.

The distinction from prescribed rectangles is explicit: the adversary here asks either for the list of orbit representatives or for the conspicuously heavy orbits, both chosen from the actual bank.

## Older cues

- [One-board coupon second moments](https://github.com/eliottcassidy2000/math/commit/57e9622bff64245c27cdbb827f5829c8a9d5c953): preserve distinct physical labels before counting sampled copies; here their separation creates the two endpoint tests.
- [Fractional divisor envelopes](https://github.com/eliottcassidy2000/math/commit/5a882919274defa060b16d70a57828839ba8069c): keep the finite witness that controls a relaxation. Here a top-load prefix is an actual available rectangle, not merely a fractional test.
- [Dyadic aliquot strata](https://github.com/eliottcassidy2000/math/commit/8d8ee56b0b723db97f079d2f0f51419240c1c01d): separate structurally different period types before taking a limit. Here all short classes have negligible target mass, but their bank-index mass cannot simply be ignored.

## Replay (JavaScript)

```js
const e=Math.exp;
function value(v,U){
 let k=0,M=0;
 for(let r=0;r<=v.length;r++){
  if(r)k+=v[r-1];
  M=Math.max(M,1-r/U-e(-k/U),e(-r/U)-1+r/U);
 }
 return M;
}
function balanced(K,r){return Array.from({length:r},(_,i)=>Math.floor(K/r)+(i<K%r?1:0));}
let partitions=0,subsets=0;
for(let K=1;K<=11;K++){
 function go(k,r,v){
  if(k){for(let a=Math.min(r,k);a>=1;a--)go(k-a,a,[...v,a]);return;}
  partitions++;
  for(let U=v.length;U<=10;U++){
   if(value(v,U)+1e-12<value(balanced(K,v.length),U))throw Error([K,v,U]);
   if(K<=8){
    const roots=v.flatMap((n,i)=>Array(n).fill(i));
    let worst=0;
    for(let mask=0;mask<1<<K;mask++){
     let n=0,used=new Set();
     for(let i=0;i<K;i++)if((mask>>i)&1){n++;used.add(roots[i]);}
     worst=Math.max(worst,Math.abs(1-used.size/U-e(-n/U)));subsets++;
    }
    if(Math.abs(worst-value(v,U))>1e-12)throw Error(v);
   }
  }
 }
 go(K,K,[]);
}
function loss(k,rho){
 if(rho===0)return 1-e(-k);
 const j=Math.floor(k/rho),p=k-j*rho;
 const f=t=>1-t-e(-(j*t+Math.min(t,p)));
 const clip=(x,a,b)=>Math.min(b,Math.max(a,x));
 return Math.max(e(-rho)-1+rho,f(clip(Math.log(j+1)/(j+1),0,p)),
   f(clip((Math.log(j)-p)/j,p,rho)));
}
const results=[];
for(const k of [0.1,0.5,1,2,3,4,8]){
 let best=[Infinity,0];
 for(let j=0;j<=20000;j++){
  let r=Math.min(1,k)*j/20000,l=loss(k,r);
  if(l<best[0])best=[l,r];
 }
 results.push([k,...best]);
}
if(Math.abs(results[2][1]-(1-Math.log(2))/2)>1e-10)throw Error(results);
return {partitions,subsets,results};
```
