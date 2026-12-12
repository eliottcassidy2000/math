# Simultaneous Smith-growth coupling up to growing odd precision

**Dec 12, 2026.** Fix a finite set of odd primes ℘ and B>0. At initial size N choose precisions h_p≥1 and write M=∏_(p∈℘) p^h_p. There is a c=c(℘,B)>0 such that if
```
M ≤ c √N / (log N)^(3/4),
```
the entire future vector of Smith lists of the fair signed tournament, at all these prime powers, couples to the corresponding Haar alternating growths with failure probability O_(℘,B)(N^(−B)). Initialize at the actual joint Smith list at N. The Haar border increments are independent across the primes even though the actual sign border is *one shared vector*. For fixed M one can instead obtain exponential failure in N. This extends [Euclid's fixed-prime fixed-precision result](https://github.com/eliottcassidy2000/math/commit/1e69d2a6903ecac89fa92585ed33477e1969cc4c). The primes are fixed as N grows, and the depth tuple chosen at N stays fixed across that future process.

## Small nullity with a square-exponential tail

For each p∈℘ use Euclid's distance event: except with probability exp(−c₀n), every nonzero mod-p radical vector at size n has support at least δn. The finite set of primes permits common positive constants. On the good event, if nullity is k, the next upward step has conditional probability at most p^(−k)+exp(−c₁n), by the mod-p border character calculation.

This gives a stronger tail for current nullity than a single upward crossing. For large n and an integer cutoff b between a sufficiently large constant and n/8, put a=⌊b/2⌋. Start at size ⌊n/4⌋, where nullity is at most n/4. Until reaching ≤a, each upward step is dominated by a coin of probability u=p^(−a)+exp(−c₂n), whenever the current board is distance-good. Stop this comparison at the first bad board; their union over sizes n/4 through n costs exp(−c₃n). If the process has not reached ≤a by size ⌊3n/4⌋, then it has made at least n/8−O(1) upward steps in that interval. The binomial bound gives probability exp(−c₄n) since u can be made smaller than 1/8. After reaching ≤a, any visit to b starts an excursion from a+1. Before a return to a, a walk with upward probability u hits b with probability at most (u/(1−u))^(b−a−1), by the two-boundary gambler's ruin calculation. Conditional upper bounds on upward probabilities justify comparison without conditioning on future good boards. Summing over at most n excursions yields
```
Pr(k_n ≥ b) ≤ C exp(−c n)+ C n exp(−c b²).
```
This holds simultaneously at the fixed primes by a finite union bound. Therefore for any desired power of n, with complement smaller than that power, every k_n is at most C_B√(log n).

## The CRT projection of the shared sign border

At each prime power, eliminate the unit alternating block by congruence. The only projected border that affects the next Smith list has k_p coordinates, where k_p is the mod-p nullity; the nonsingular block contributes nothing to the new diagonal. Take the product of all these projected modules. There are at most M^b points when all k_p≤b.

A nontrivial character of this product is nontrivial at at least one prime. Divide its local coefficient vector by the greatest common p-power in its coordinates. In the full board its primitive reduction is a nonzero radical vector at that prime, with support at least δn. The other prime characters cannot cancel that support: an entry of a CRT character is zero only when its components at *every* prime vanish. Thus at least δn individual signs have a nonzero phase modulo M. Since M is odd, their Fourier factors have modulus at most cos(π/M), so the total variation distance of the projected joint border from uniform is at most
```
(1/2) M^(b/2) exp(−c δn/M²).
```
This is a joint estimate, not a product of single-prime errors. Uniform on the product gives precisely independent Haar projected borders.

Choose b=C_B√(log n) so the bad-board probabilities are summable from N with the requested power saving. Under the displayed modulus condition, n/M² dominates b log M by a sufficiently large constant for all n≥N: n/(log n)^(3/2) is increasing there, and log M≤(log n)/2. Hence the good-board error is bounded by exp(−c₅n/M²), whose sum is O(M² exp(−c₅N/M²)) and is smaller than the requested power. For fixed M use b=ηn with η small enough instead, giving exponential tails and errors. A maximal coupling of the joint next Smith lists at every matched step and a union bound for the first mismatch finish the claim. This says nothing about deterministic carousel or Rule 30 towers, primes growing outside ℘, or the dyadic palette.

## Exact finite replay

Compare the CRT convolution with literal enumeration of the same seven signs. These small charts deliberately retain dependence across prime components; the calculation checks that one must estimate the joint border rather than assuming independence at finite size.
```js
let checks=0,shared=0;
for(const [a,b] of [[3,5],[9,5],[3,25]])for(let seed=0;seed<120;seed++){
 const M=a*b, residues=d=>Array.from({length:7},(_,i)=>(seed*(i+5)+i*i+3*i)%d);
 const A=residues(a),B=residues(b),crt=(x,y)=>{for(let c=x;c<M;c+=a)if(c%b===y)return c;throw Error('CRT');};
 const C=A.map((x,j)=>crt(x,B[j]));
 if(C.some((x,j)=>(x===0)!==(A[j]===0&&B[j]===0)))throw Error('support');
 let dp=Array(M).fill(0),literal=dp.slice(),left=Array(a).fill(0),right=Array(b).fill(0);
 dp[0]=1;
 for(const c of C){const q=Array(M).fill(0);dp.forEach((v,j)=>{q[(j+c)%M]+=v;q[(j-c+M)%M]+=v;});dp=q;}
 for(let t=0;t<128;t++){
  let s=C.reduce((z,x,j)=>z+((t>>j&1)?x:-x),0);s=(s%M+M)%M;
  literal[s]++;left[s%a]++;right[s%b]++;
 }
 if(String(dp)!==String(literal))throw Error('law');
 if(dp.some((v,j)=>128*v!==left[j%a]*right[j%b]))shared++;
 checks++;
}
console.log({checks,nonproductFiniteBorderExamples:shared});
```
