# Chord-gap autocorrelation at all fixed lags

For a uniformly chosen pair of adjacent-gap indices separated by fixed rank k≥1, let the two normalized gaps in order be L_m,R_m. If u,v>0, q=u+v>1, x=2^q and ρ=1−1/x, then
```
E[L_m^u R_m^v] ~ 2 sqrt(pi m) (x²/[4(x−1)])^m
      [2^(−kv) x^(−1) E Z_(1/x)^q + 2^(−ku) ρ E Z_ρ^q].
```
Here Z_b is the binary fraction with independent Bernoulli(b) digits. In particular the lag-k Pearson correlation tends to **2^(−k)**. This extends [the adjacent mixed moment](https://github.com/eliottcassidy2000/math/blob/826ef7a872790c1675990e389fdfe8a84c1f8488/research/erdos-chord-palindrome-adjacent-gap-mixed-moments-half-shadow.md); it is an asymptotic for fixed k, not a uniform growing-lag assertion.

### Two-sided test at a tilted gap

Use probability proportional to g^q on the marked central gap. By the [single-gap prefactor](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md), with probability tending to one its longer carry has linear length, the short one is tight, and the free prefix has positive limiting densities of both digits. The two dominant types have weights proportional to x^(-1) E Z_(1/x)^q (long ones) and ρ E Z_ρ^q (long zeros). Conditional on the counts the prefix before size tilt is uniform fixed-weight. The normalized tilted weight is bounded on each sector and its mean has a positive limit. Thus the elementary estimates for fixed terminal prefix bits and tight terminal run lengths transfer to the tilted law, by bounding the tilted probability of a bad event by a constant times its untilted probability on that sector.

On the marked shadow side (right for long ones and left for long zeros), the [geometric shadow](https://github.com/eliottcassidy2000/math/blob/3e967674246b68c9ec2c6745ff0b1fc8544187fd/research/chord-palindrome-macroscopic-geometric-carry-shadow.md) gives g_neighbor/g→2^(−k). On the other side the ratio has distance o_P(1) from {0,2^k}. To see this explicitly in the long-zero case:
1. If the pivot short ones-run has a≥2, its upper address ends in a−1 ones after many zeros. Among the addresses agreeing before its last T=a−1+k bits, that upper address is the lexicographic minimum; at least k more have the same prefix. Every next gap through rank k has pivot of bounded length inside this tail. Its normalized score is bounded in terms of T, so its ratio to the mark tends to zero.
2. If a=1, the upper address has a single last one followed by a long zero run. Moving forward shifts that one left through preceding zeros, one place at each step. Each successive pivot there increases the long zero count by exactly one, and changes the large common prefix only at its end. The normalized gap at step j, divided by the original gap, is asymptotic to 2^j (on the same finite-prefix probability events as the single-gap estimate). Moving from one upper endpoint to the next pivot, that pivot has one more trailing zero than the previous one and its a is the length of the current final one-block before those zeros. Repeat until that next pivot has a≥2, then apply item 1 beyond it.
3. In k steps the terminal prefix runs inspected have tight lengths; the relative formulas hold uniformly after bounding those lengths, and the event of exceeding the bound can be discarded. The long-one case uses the identical lexicographic statement with zero and one interchanged and the rank direction reversed, working inside the bucket with initial 1 fixed. The long-one slope normalization is g/2^(a−1); the long-zero one is g/2^b.

### Do not integrate an unbounded ratio

For each pair i,i+k, assign it to its larger gap (break ties by index). Writing T_m=Σ_i g_i^q, the mixed sum divided by T_m becomes the tilted expectation of two **bounded** contributions: at offset +k use (g_(i+k)/g_i)^v if i has been assigned the pair, and at offset −k use (g_(i−k)/g_i)^u if i has been assigned it. Missing offsets contribute zero. On the non-shadow side, a ratio approaching 2^k is above one so is excluded, and a ratio approaching zero contributes zero. The shadow side gives 2^(−kv) when the carry is long ones and 2^(−ku) when long zeros. Combine with the two-component single-gap prefactor. This argument does not assume convergence of the unbounded ratio, and uses only tight short runs.

For u=v=1 both sector multipliers are 2^(−k). First moments are O(sqrt(m)) and the second moment is exponentially larger. Removing finitely many end gaps has negligible effect, since an individual normalized gap is O(2^m) and the number of gaps is asymptotic to 4^m/(2 sqrt(pi m)). This yields the Pearson statement.

### Direct finite check of the trend

The following exact gap sums, for m=5,7,9, produce ratios moving toward 1/2,1/4,1/8,1/16,1/32 at the five fixed lags. Finite convergence is slower at the larger lags. No claim of Chan–Pak attainment is made.

```js

function* W(n,k,s='1'){if(!n){if(!k)yield s;return;}if(n>k)yield*W(n-1,k,s+'0');if(k)yield*W(n-1,k-1,s+'1');}
function H(s){let h=0n,x=0n,p=0n;for(const c of s+[...s].reverse().join('')){let a=BigInt(c);if(!a)h+=x+p;x=2n*x+a;p=a;}return h;}
function check(m){
 let prev=null,g=[];for(const w of W(2*m-1,m-1)){let h=H(w);if(prev!==null)g.push(prev-h);prev=h;}
 const den=g.reduce((s,x)=>s+x*x,0n);return Array.from({length:5},(_,j)=>{
  let k=j+1, z=0n;for(let i=0;i+k<g.length;i++)z+=g[i]*g[i+k];return Number(z*1000000n/den)/1e6;});}

for(const m of [5,7,9])console.log(m,check(m));
```
