# The typical signed cost of a randomly shifted coefficient wheel

The [Jacobsthal last-direction theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfb24e599a617f5752a4840f7725a4abdae2770d/sources/fermat-project11-small-prime-jacobsthal-coefficient-budget.md) gives the exact robust cost floor(J(N)/2) for one direction in an already supplied common bank. Here is the exact finite distribution, with an unconditional limiting law in a specified random-offset model. The law is not a statement about the released Project 11 offsets or consecutive primes.

## Finite law

There is one nonzero read per prime dividing a squarefree N. Let its single forbidden residue be independently uniform modulo that prime. The CRT shift T of all forbidden residues is then uniform modulo N, and a signed coefficient c passes iff (c−T,N)=1. Write g_i for the cyclic gaps of the reduced residues, including the gap back to the first residue, and put ρ=φ(N)/N. Let Z be the minimum absolute passing coefficient. For integer r≥1:
```
Pr(Z >= r) = (1/N) sum_i max(g_i-2r+1,0),
E[Z]       = (1/N) sum_i floor(g_i^2/4).
```
Each gap contributes the integer sites at least r from both endpoints, or, for the mean, its triangular distance sum. This is sampling a uniform *site*, not a uniform *gap*: a gap of length g is entered with weight g. For N=210 the largest radius is 5 but the exact mean is 283/210, about 1.348.

## Limit and independence

As ρ→0, the scaled nearest-left and nearest-right distances converge jointly to independent rate-one exponentials. Indeed both distances exceeding specified scaled thresholds is exactly the event that one contiguous interval, of rescaled length the sum of the thresholds, contains no reduced residue. The interval has uniform starting point. [Hooley's zero-count limit](https://doi.org/10.5486/PMD.1965.12.1-4.06) applies at that length. Thus ρZ converges to the rate-two exponential. Ties among nearest nonzero candidates have probability at most ρ (one midpoint per gap), and reflection pairs the two signs away from ties. The nearest signed coefficient scaled by ρ therefore converges to the symmetric law with density exp(−2|x|).

The convergence holds in every fixed absolute moment. For a uniform interval of length h with hρ≥1, apply the [Montgomery–Vaughan centered moment bound](https://annals.math.princeton.edu/1986/123-2/p04), stated as (16) in [Montgomery's account](https://hrj.episciences.org/168/pdf#page=6), with any fixed sufficiently large even order k. A zero count differs from its mean by hρ, so the zero-count probability is O_k((hρ)^(−k/2)). This gives a uniform integrable bound for each fixed moment of ρZ (there are no zero-count intervals of length ≥N). In particular E[Z]∼1/(2ρ) and Var(Z)∼1/(4ρ²). On a growing primorial wheel the characteristic scale is asymptotically e^gamma log(y)/2 in mean, where y is the largest included prime.

For several directions in a *fixed* peel order, groups of primes are disjoint. Give each prime an independent uniform affine offset and choose the nearest passing coefficient in each group, using any fixed tie rule. Conditional on the entire history of earlier groups, the fresh group's forbidden residues remain independently uniform: earlier coefficients translate the residues by known amounts, and the directional vectors are fixed. Consequently the chosen coefficient magnitudes are exactly independent even though the forward pass is adaptive. This gives an exact convolution law for the sum of weighted coefficient magnitudes and a corresponding upper bound on the chosen packet's actual norm. Neither independence nor optimality is claimed for arbitrary pre-existing offsets, a data-dependent order, or the globally shortest simultaneous packet.

## Why the model boundary matters

In a homogeneous first direction there may be no offset randomness at all: when T=0 the minimum radius is always 1 for N>1. This contrasts both with the growing typical radius under uniform shifts and with the sharp robust radius. The [bounded-factor prime-tape result](https://github.com/eliottcassidy2000/math/blob/1febda5cc57c9b73401623b5a93782558bf309f4/research/ramanujan_gilbreath_rational_prime_tape_bounded_omega_rigidity_20261215.md) uses CRT plus actual Shiu strings to realize particular arithmetic addresses; no such theorem about the released pivot offsets follows here. The actual test would need the distribution or exact form of those offsets after choosing a genuinely common residual coefficient bank.

## Exact replay

The scan checks the full shift distribution against the gap-sum identity for four primorial wheels, up to 510510.
```js
const banks=[[2,3,5,7],[2,3,5,7,11],[2,3,5,7,11,13],[2,3,5,7,11,13,17]];
for(const ps of banks){
 const N=ps.reduce((a,b)=>a*b,1),bad=new Uint8Array(N);
 for(const p of ps)for(let n=0;n<N;n+=p)bad[n]=1;
 const unit=[];for(let n=0;n<N;n++)if(!bad[n])unit.push(n);
 const G=unit.map((z,i)=>(i+1<unit.length?unit[i+1]:unit[0]+N)-z),rho=unit.length/N;
 let next=0, prev=unit.at(-1)-N;let observed=new Uint32Array(Math.max(...G)+1),sum=0;
 for(let n=0;n<N;n++){
  while(next<unit.length&&unit[next]<n)prev=unit[next++];
  let R=Math.min(n-prev,(unit[next]??(unit[0]+N))-n);
  observed[R]++;sum+=R;
 }
 for(let r=1;r<observed.length;r++){
  let brute=0;for(let h=r;h<observed.length;h++)brute+=observed[h];
  if(brute!==G.reduce((x,g)=>x+Math.max(g-2*r+1,0),0))throw Error("tail");
 }
 if(sum!==G.reduce((x,g)=>x+Math.floor(g*g/4),0))throw Error("mean");
 console.log({N,rho,scaledMean:rho*sum/N,mean:sum/N,worst:Math.max(...G)>>1});
}
```
