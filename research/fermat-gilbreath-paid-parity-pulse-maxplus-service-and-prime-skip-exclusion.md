# The paid parity pulse: exact integer resets from one extra orange bit, and a finite anchor excluding the 37 rail

2026-12-18. Answer to the request to promote a named binary pulse to an actual reset, alongside the [reverse-complete driver theorem](https://github.com/eliottcassidy2000/math/blob/334a33db99667861fe35cf8c0c80e62a15134687/research/gilbreath-reverse-complete-driver-sharp-terminal-aperture.md), [last-defect witness](https://github.com/eliottcassidy2000/math/blob/b7738e9cd7d46477a7d9d87aaeadd12d81f34345/research/gilbreath-reverse-completeness-exact-aperture-witness.md), and [37 fixture](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md).

All heights in this note are in half-gap units, before the final comparison with the leading 1. A reset is moving halfheight 0 with driver 1, hence true 0 -> 2 in the original difference array.

## 1. A sharp parity-promotion budget

Let x_{i+1}=|x_i-b_i|, with nonnegative integer drivers. Write x_i=2h_i+eps_i and b_i=2d_i+eta_i, where eps and eta are parity bits. The following is exact:
```
alpha_i = [eps_i=0, eta_i=1]   (upward parity pulse)
beta_i  = [eps_i=1, eta_i=0]
eps_(i+1) = eps_i XOR eta_i
h_(i+1) = max(h_i-d_i-alpha_i, d_i-h_i-beta_i).
```
Thus the quotient h is an integer 'heat' charge. In particular an upward parity pulse at a unit driver either resets (h_i=0) or spends exactly one heat unit. Every other driver increases h by at most d_i, as follows directly from the two branches. Let A=sum alpha_i, E=sum d_i, and O count the marked upward pulses with d_i>=1. Every upward pulse not at a unit driver can miss its reset, so if R counts actual 0->1 resets,
```
R >= A - h_start + h_end - E - O >= A - h_start + h_end - 2E.
```
No cap-two hypothesis. A single defect of halfheight 3 hides exactly two upward parity pulses: start at 0, use the driver packet (3,1,1,1), and obtain the moving heights 0,3,2,1,0. It spends E=1 and hides A=2, attaining the factor 2. Repeat that packet, or precede it by enough unit drivers to cool an initial even height 2h. Therefore the bound is sharp as a uniform charge law; high odd drivers consume real budget, not just their parity bit.

The [infinite dyadic anchor count](https://github.com/eliottcassidy2000/math/blob/a16cb7c5b60dcdc2d27772bf2b101f574dc15642/research/fermat-gilbreath-infinite-dyadic-anchor-pulse-supply-and-multipartite-read-banks.md) gives A>=floor(W/2) on a strip with W odd drivers. Consequently a sufficient new target is E/W < 1/4 with enough margin for the initial heat, or the sharper E+O condition. Unlike requiring every driver to be binary, this allows a positive, priced density of high defects. The estimate does not assert such a ratio for all actual primes.

## 2. The max-plus marked pulse certificate, with a single orange bit

Suppose d_i has only an integer interval reading ell_i<=d_i<=u_i. Start with a valid H_0>=h_0. The exact branch identity yields the rigorous upper envelope
```
H_(i+1) = max(H_i-ell_i-alpha_i, u_i-beta_i).
```
This is the composition law of the two-parameter maps f_{c,a}(H)=max(H-c,a):
```
(c,a) followed by (C,A) -> (c+C,max(a-C,A)).
```
In particular the prefix upper bound is the maximum of the initial heat minus total service and every previous deposition minus its later service. It retains the named deposition address.

At a marked pulse i with alpha_i=1, if H_i=0 and the driver has d_i=0, then x_i=0, b_i=1: **the pulse has been promoted to an exact reset**. This does not require knowing the intervening moving heights. Even one additional flag orange=[d_i>0] on each driver gives ell_i=u_i=0 when the flag is off, and ell_i=1,u_i=G when it is on. For an actual prime prefix take G=floor(half of the largest previous prime half-gap); all later differences of the odd-prime gap array have height at most that maximum, by |a-b|<=max(a,b) for nonnegative a,b. A second option reads just the dyadic bucket of d_i, with ell_i=2^k, u_i=2^(k+1)-1. Both are genuine coarse readings, in addition to the Rule 90 parity bit.

**Actual-prime replay through 3,000,000** (216,815 endpoints excluding prime 2; p=3 not tested). Of the 216,814 tested endpoints, precisely 5,7,11,31 have no local unit rise before the last even fold in this scan. All others have a rise certified by *each* of the following envelopes:

|reader|latest certified output row|prime attaining latest row|certified at the actual earliest rise|
|---|---:|---:|---:|
|literal first rise|115|1357337|--|
|exact driver quotient upper envelope|115|1357337|106839|
|dyadic bucket|127|1313761|69958|
|one orange flag + global cap|281|2011939|254|

Thus for every genuine p>=37 through three million, parity plus one additional per-cell flag certifies a named integer reset in at most 281 rows, without reading the moving integer heights. This uses the global half-gap maximum 74 in that range (updated to the actual previous maximum at each prime). The worst extra delay is 271 rows, at 2011939; its actual first rise is row10, while the coarse observer needs row281. Coarse reading and early stopping have a measurable tradeoff.

```js
const B=3000000,H=384,is=new Uint8Array(B+1).fill(1);
is[0]=is[1]=0;
for(let p=2;p*p<=B;p++)if(is[p])for(let j=p*p;j<=B;j+=p)is[j]=0;
let D=new Int32Array(H+1),N=new Int32Array(H+1);D[0]=2;
let i=0,prev=2,maxGap=0;
let stats=Array.from({length:4},(_,k)=>({k,count:0,max:[0,0],
 sum:0,except:[],early:0,maxDelay:[0,0]}));
for(let p=3;p<=B;p++)if(is[p]){
 i++;let n=Math.min(i,H);N[0]=p;
 for(let j=0;j<n;j++)N[j+1]=Math.abs(N[j]-D[j]);
 if(i>=2){
  let h=(p-prev)/2,eps=h%2,U=[h>>1,h>>1,h>>1],first=[0,0,0,0],G=maxGap>>1;
  for(let j=1;j<n&&j<i-1;j++){
   let b=D[j]/2,v=N[j]/2,d=b>>1,eta=b&1,
    alpha=Number(!eps&&eta),beta=Number(eps&&!eta);
   if(v===0&&b===1&&!first[0])first[0]=j+1;
   for(let k=0;k<3;k++)if(U[k]===0&&!eps&&b===1&&!first[k+1])first[k+1]=j+1;
   let lo=d?1<<(31-Math.clz32(d)):0,hi=d?2*lo-1:0;
   U[0]=Math.max(U[0]-d-alpha,d-beta);
   U[1]=Math.max(U[1]-lo-alpha,hi-beta);
   U[2]=Math.max(U[2]-(d?1:0)-alpha,(d?G:0)-beta);
   eps^=eta;
   if(first[0]&&first[1]&&first[2]&&first[3])break;
  }
  for(let k=0;k<4;k++){
   let s=stats[k],f=first[k];
   if(f){s.count++;s.sum+=f;if(f>s.max[0])s.max=[f,p];
    if(k&&f===first[0])s.early++;
    if(f-first[0]>s.maxDelay[0])s.maxDelay=[f-first[0],p];
   }else s.except.push(p);
  }
  maxGap=Math.max(maxGap,h);
 }
 prev=p;[D,N]=[N,D];
}
console.log({i,stats,maxGap});
```
 The first reset and the first provable reset are different marked positions; the bound is safe but may forget a nonzero lower endpoint. For an actual high pulse on a moving driver, the same calculation applied to the preceding column certifies the driver unit; a raw unit flag is itself enough when supplied.

## 3. Exact parity-specific terminal aperture (all nonnegative half-gaps)

Fix initial parity sigma, S=sum b_i, and eps_end=sigma XOR (S mod2). The allowable half-gap range h=0 or positive, h<=S+1 of that parity, is exactly h<=S+eps_end. Here x_0=h denotes the half-gap, not the quotient heat. In the exact-driver envelope ell_i=u_i=d_i,
```
c_i=(b_i+eps_(i+1)-eps_i)/2,
a_i=(b_i-eps_i-eps_(i+1))/2.
```
The telescoped service on the whole suffix gives an exact necessary and sufficient condition for *every* h of that parity in this range to have terminal height <=1:
```
b_i <= S_after(i) + eps_i + eps_end   for every i.
```
Sufficiency: max-plus envelope H_final is at most zero. Necessity: if the inequality fails, use the named input h=P_i+eps_i where P_i=sum of drivers before i. The prefix follows the subtraction branch and arrives at eps_i. The defective comparison reflects to b_i-eps_i>S_after+eps_end, then the rest subtracts, leaving a value >1 (same final parity). This checks the same driver order, not just its sum. In particular a defect of size two can be harmless on the odd/odd parity rail, though the other parity fails. This condition was checked against literal evaluation of all h in 7,810 small driver/parity cases (lengths 1..5, b in 0..4).

For strictly positive half-gaps the zero witness is the only special case: P_i=0 and eps_i=0, which means an even starting class and the first nonzero driver. If that driver's excess over the remaining mass is exactly eps_end+2, all positive even h in the aperture are safe once every later inequality passes. In fact any h>=2 folds there into the suffix aperture. If the excess is >=eps_end+4, h=2 still fails. This recovers the skipped-37 exception on the correct rail.

As also independently obtained in [Parmenides's concurrent last-reflection spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/5a616d83bda9cf663e82ab656226cf69a170d82c/abstract-concepts/gilbreath-last-reflection-superlevels-sharp-aperture-fragmentation.md), an exact description of holes in the full aperture is the union, over all ordinary defects b_i-S_after>=2, of the preimage of [0,b_i-S_after-2] under the prefix folding maps. One direction follows by taking the last strict negative comparison of a bad trace; the other follows because the suffix must purely subtract after such a fold. Each defect therefore creates at least the integer interval |h-P_i|<=b_i-S_after-2 (intersected with the aperture), by nonexpansiveness of absolute difference and the exact zero at h=P_i. The whole preimage is obtained by reflecting and clipping finite interval unions. This is the right object for prime-wheel filtering of a defect, rather than just checking one height-three witness.

## 4. The 37 driver family is impossible in the genuine prime array beyond 29

The general skipped-prime driver has form (a,1,0^m,1), with at most two nonzero parity bits at rows >=2, whatever a or m is. Use the earlier dyadic anchor theorem with merely P=16, H=2. Among all 16 reversed 16-windows inside the first 31 odd primes (ending at 131), the minimum high Boolean-Newton weight is 5, attained at zero-based start 1. This forces at least five actual odd halfheight pulses at row>=2 in every genuine future endpoint >=131. It excludes the whole family, for all future primes, without height or any conjectural prime distribution.

The remaining literal true prefixes through 131 contain precisely:
```
11 (2,1,1)
13 (1,1,0,1)
17 (2,1,0,0,1)
19 (1,1,0,0,0,1)
23 (2,1,0,0,0,0,1)
29 (3,1,0,0,0,0,0,1)
```
No amplitude >=4 occurs, so the reverse-incomplete variant of the 37 rail never appears in any genuine prime prefix. Prime-labelled skipped histories, even arbitrarily long ones, can enter it; the fixed initial anchor is exactly the difference. This is an all-endpoint exclusion of one structured family, not the full conjecture.

Likewise the qualitative infinite-pulse theorem implies that any sequence of genuine reverse defects confined to bounded depths must have b_i -> infinity along that sequence; bounded-height defects at bounded depths disappear eventually. It does not exclude moving-depth or unbounded-height defects.

## 5. Archive transfers

- [Tropical rank-two ternary-address chart](https://github.com/eliottcassidy2000/math/commit/8b4f56704a936bd73bcd2e4dd000bf2362605438): exact valuation exchange preserves a named integer coefficient by using a leading unit. Here the upward parity pulse is an explicit discrete service unit while the quotient heat is the extra magnitude register. The max-plus monoid is an exact envelope, not an approximation of the original folded map.
- [AMM 12592 middle-weighted Pascal decomposition](https://github.com/eliottcassidy2000/math/commit/0ed2c551a9c251fde0c91f3fc583e195fed182ef): correct parity alone still overshoots tiny endpoint coefficient boxes. The new inequality prices that missing mass via E and O; at one height-three defect a parity-only proof can lose two genuine resets.
- [Per-root tournament arborescence vector](https://github.com/eliottcassidy2000/math/commit/812e8f12bc7c3f31013798c8d67d33093373a81e): two order-seven tournaments share total 1680 and path count 47, distinguished by their named stationary arborescence vectors. Here the skipped histories at terminal 47 share apex 1 but differ by a named amplitude. The receiver requires the correct address-vector, not merely global weight.

The remaining challenge for Gilbreath is actual integer height control sufficient for the paid parity certificate, or a proof that every genuine driver satisfies the parity-specific aperture conditions at its true next half-gap. No new general prime-gap bound is asserted.
