# Wider-band Gilbreath colors: the five-color sequence and the shifted density

[Erdős's corrected two-edge criterion](https://github.com/eliottcassidy2000/math/blob/0a638af6e21fd38736305fab64693d2f5628a588/research/gilbreath_near_dyadic_two_edge_wide_band_exact_repair_20261215.md) and [Littlewood's corrected spectrum](https://github.com/eliottcassidy2000/math/blob/5341e2921982db92bbbb30b97140c6e5ed8cdc35/research/gilbreath_right_edge_excess_linear_band_two_spectra_20261215.md) allow a charge at B's left exterior when it also fits A's budget. This gives an exact count, an infinite five-color sequence at that new threshold, and different densities beyond it. Everything below is in the same nonnegative integer pinned-wall model and in the band of the corrected two-edge criterion, not a census of prime windows.

Let k be odd, E≥2 even, r=k+E, z=E/2, and
```
B_n = 4n − s_2(n),
n = max{j : B_j ≤ z},   d = z−B_n.
```
Here s_2 is binary digit sum. The gap B_(n+1)−B_n is 3+ν_2(n+1). The exact number of colors has the following compact form:
```
d                0        1 or 2      3                         ≥4
colors           6          8         4 + 1_(E≥k−1) + 1_(E≥k)     4
```
In particular the only odd count is five; it is possible exactly at E=k−1 and d=3.

## The two-owner calculation

Use the four always attainable exterior colors. The double-inner pair contributes two more at d=1,2. Without the left gate the single-inner pair contributes two at d=0,1,2. The left gate can spend two units of B's half-defect and is legal for outside-left flag a∈{0,1} exactly when E≥k−1+a. It therefore expands the single-inner support on a nonredundant position precisely when z−1 belongs to a block's first three positions and z does not. Because the blocks are separated by at least three, this is exactly d=3, not a later position. Changing the A budget by one can now add just one of the two formerly paired colors. For E below the threshold the old 4/6/8 pattern is unchanged.

At E=k−1 the condition d=3 says z=B_n+3 and ν_2(n+1)≥1, i.e. n is odd. Consequently the entire five-color sequence is
```
k = 8n − 2 s_2(n) + 7,     E=k−1,      n=1,3,5,...
```
The first values of k are 13,27,43,57,75,89,105,119. All are in the corrected band. In fact for k≥11 odd and E=k−1 the high-fold cutoff H is at most (k+3)/2: 2^((k+1)/2)>4k at k=11 and thereafter, which verifies 2^(H−1)>2H+3E at that trial H. Then 2(k+2−H)>E, and the two simple bounds r<2^(k−1) and r<binom(k,2) are immediate. Thus the five-color sequence has density 1/8 among odd k, with logarithmic endpoint counting error. No claim is made about other parameter bands where the two-edge criterion is unavailable.

## Above the gate the density change is exact

For E≥k+1 both single-inner flags are allowed at d=3. The color counts in a block are now 6,8,8; if there is a fourth position it reads 6; all later positions in the block read 4. An extra 6 occurs exactly for odd n. For the ideal above-gate stripe on all z≥0, excluding the endpoint B_n, this yields exact counts by color:
```
8 colors: 2n
6 colors: n + floor(n/2)
4 colors: n − s_2(n) − floor(n/2).
```
As B_n=4n−s_2(n), the densities for 8,6,4 are respectively 1/2,3/8,1/8. This gives the actual above-gate counts on any contiguous interval within the corrected band by subtracting two prefix counts and at most two incomplete-block contributions. Each color contributes at most two entries per incomplete block except 4, whose block length is itself logarithmic. For example, a fixed fractional band k+1≤E≤λk with 1<λ<2 is valid for all sufficiently large k and has these densities with O(log k) count errors. The average number of colors rises from 13/2 in the narrow-band stripe to 27/4 in the above-gate stripe.

The log-order error for each ideal stripe count cannot be improved to o(log z) uniformly: at z=B_n the deviations from the new densities are s_2(n)/2, 3s_2(n)/8−(n mod 2)/2, and −7s_2(n)/8+(n mod 2)/2, attained logarithmically along n=2^j−1. This is an endpoint imbalance of the binary carry census, not a prime distribution statement.

A direct comparison of the simplified table with the corrected criterion gives 244,201 valid (k,E) checks for odd 11≤k<1000, 2≤E<2k even (restricted to the source band). The proof uses the actual attainable-color criterion and not the replay. The surviving arithmetic task is to say which of these pinned-wall colors occur in consecutive-prime cones, and whether any of those can constrain the next wall entry.

## Independent parity result, and lifting its six actual candidates

[Gauss independently obtained the five-width sequence and the same limiting densities](https://github.com/eliottcassidy2000/math/blob/c48b97f1d8e0490c9e4b2621dc4bb32beb2c0d6f/research/gilbreath_wide_band_restored_color_width_spectrum_and_prime_screen_20261215.md) and found six restored k=13 parity sites. We can resolve all six in integers without computing a prime-2 wall. Start with the first 262,144 half-gaps between consecutive odd primes, from 3→5 through final prime 3,681,151. The entire finite half-gap row is binary at depth 112; hence every later row on its shrinking support is binary and is computed exactly by XOR, not just modulo 2. This computation is wholly to the right of the wall, using no wall assumption.

For the six starts from Gauss, the actual first-column heights are the reported parity pattern with 1 replaced by 2. At each, both actual parents A and B have height **2**, not the required B=16,334. Thus the parity candidates in that data are not overflows. More generally no cell wholly to the right of prime 2 within this cooled finite support can have even height greater than 2. This is a finite arithmetic exclusion, not the assertion that prime rows cool at a bounded depth uniformly, or that the prime-2 wall is 1 there.

Replay:
```js
const n=262144, sieve=new Uint8Array(4000001), P=[];
for(let p=2;p<sieve.length&&P.length<n+2;p++) if(!sieve[p]){
  P.push(p); for(let j=p*p;j<sieve.length;j+=p) sieve[j]=1;
}
if(P.length!==n+2) throw Error("sieve limit");
const g=new Int32Array(n);
for(let i=0;i<n;i++)g[i]=(P[i+2]-P[i+1])/2;
let d=0;
for(;;){
  let high=0;for(let i=0;i<n-d;i++)high=Math.max(high,g[i]);
  if(high<=1)break;
  for(let i=0;i<n-d-1;i++)g[i]=Math.abs(g[i+1]-g[i]);
  d++;
}
function at(t,j){
  if(t<d||j+t>=n)throw Error("outside cooled support");
  let v=0,u=t-d;for(let k=u;;k=(k-1)&u){v^=g[j+k];if(!k)break;}
  return 2*v;
}
const sites=[4632,33955,43580,196544,218111,225268];
console.log(d,P.at(-1),sites.map(s=>[s,at(s,13),at(s+1,13)]));
```
Depth t here is measured from the odd half-gap row; a first-column color starting at time s means the paired parents have this depth at successive times s,s+1 and column offset 13 from the half-gap origin.
