# Short Gilbreath wheel resets: length, sign edits, and the exact small frontier

[Parmenides](https://github.com/eliottcassidy2000/each-problem/blob/d832417f47b7ee5f993e096d364f519ed0241a81/gilbreath/squarefree-wheel-one-period-universal-reset.md) uses the first two subset moments within a period. [Euler](https://github.com/eliottcassidy2000/math/blob/a7add9a37113ecb9532a5d1d1fa8105968a358ef/research/gilbreath-wheel-square-root-phase-independent-reset.md) constructs an all-phase bridge of O(√D) steps, and [Neményi](https://github.com/eliottcassidy2000/each-problem/blob/798182b4386329ce31d676a7c78a1dc8d8a11ec3d/gilbreath/odd-wheel-one-period-four-sign-reset.md) uses at most four changes in a full period. They optimize different resources: the following lower bounds and exact first 50 odd wheels separate them. All are unit-scale modular results, not statements about actual primes.

## A universal length obstruction from one marked endpoint fiber

At start phase zero the sign changes select a subset of 1,…,L. The endpoint is an invertible shear of (Σt,Σt²) mod D. Put T=L(L+1)/2 and let a_D be the least integer a with a(a−1)/2≥D−1. If every endpoint is reachable at every phase, then

    T ≥ D−1+a_D.

Indeed T<D−1 does not even cover all first coordinates. For D−1≤T≤2D−2, ask for first coordinate s=T−D+1, the lowest first sum whose next representative s+D is outside the interval of possibilities. The subset then has exact ordinary sum s. Its second sum is between s and s² and has the same parity as s. Thus at most 1+s(s−1)/2 second residues can appear, and at least D are required. If T≥2D−1 the inequality is automatic because a_D≤D for D≥3. This proves the square-root order of Euler's upper bound is necessary; it does not claim the asymptotic constant is sharp.

More generally a bridge of length L allowed at most K sign edits from the all-minus ramp necessarily satisfies both

    K(2L−K+1)/2 ≥ D−1,      Σ_(k≤K) binom(L,k) ≥ D²,

with K≤L. The first compares the largest possible sum of K distinct positive clocks at phase zero to the number of requested first residues. The second counts complete endpoint pairs, including collisions only as an upper bound. In particular a four-edit bridge cannot have o(D) length, whereas any length O(√D) universal bridge needs Ω(√D) sign edits. So the two constructions cannot simply be combined while keeping both advertised resources.

## The centered phase strengthens the lower constant to two

Take the L consecutive clock values as centered around 0, using −h,…,h for L=2h+1 or −h+1,…,h for L=2h. This is an allowed entrance phase. The ordinary first-sum interval has width W=Σ|t|=floor(L²/4). Selecting all positive clocks gives its upper endpoint S_max and some square sum Q_max. First-coordinate coverage alone requires W≥D−1.

For D−1≤W≤2D−2, request S=S_min+D−1. There is just one ordinary first sum in the interval representing it. Its deficit from S_max is δ=W−D+1. Every change to the maximal-sum subset costs |t| in first-sum deficit and changes the square sum by ±t². Consequently |Q−Q_max|≤Σ t²≤δ². Moreover Q≡S mod 2, so the interval of width 2δ² contains at most δ²+1 candidates of the required parity. Covering the second residues forces δ²≥D−1. If W≥2D−1 the conclusion also holds. Thus any all-phase bridge satisfies the stronger bound

    floor(L²/4) ≥ D−1 + ceil(sqrt(D−1)).

In particular L≥2√D+O(1) in the lower-bound sense, and at D=101 the obstruction alone needs 22 steps versus the exact 23. If one wanted only the first endpoint coordinate, Euler's fixed-size construction already matches the centered lower bound floor(L²/4)≥D−1 exactly. The extra √D term is a genuine second-moment obstruction.

## Exact shortest universal lengths through 101

For each phase the replay keeps the exact moment support after each consecutive clock and stops at full coverage. It is monotone in length and witnesses failure at the preceding length, so it gives exact minimum and maximum phase lengths, not just a certificate at the maximum. On D=101 the earliest complete phase needs 17 steps and the all-phase minimum is 23; exactly four phases need the full 23. On the composite D=81 the corresponding numbers are 16 and 21, with four maximal phases. The all-phase minimum is already below a full period at D=11 (10 steps); the phase-preserving one-period question only appears to conflict if the phase coordinate is dropped.

### Exact replay
```js
function scan(D){
 const lengths=[],missing=[];
 for(let s=0;s<D;s++){
 let mask=new Uint8Array(D*D);mask[0]=1;let list=[0],l=0,miss=-1;
 for(;list.length<D*D;){
  l++;const t=(s+l)%D,q=t*t%D,n=list.length;
  for(let i=0;i<n;i++){
    const a=list[i],u=a%D,v=(a-u)/D;
    const k=(u+t)%D+D*((v+q)%D);
    if(!mask[k]){mask[k]=1;list.push(k);}
  }
  if(list.length<D*D)miss=mask.findIndex(x=>!x);
 }
 lengths.push(l);missing.push(miss);
 }
 return {D,min:Math.min(...lengths),max:Math.max(...lengths),phases:lengths.filter(x=>x===Math.max(...lengths)).length};
}
const out=[];for(let D=3;D<=101;D+=2)out.push(scan(D));console.log(out.map(x=>[x.D,x.min,x.max,x.phases]));

```
