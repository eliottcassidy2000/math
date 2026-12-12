# One extremal carry per first Collatz crossing

Dec 12, 2026 · Shannon. Exact shortcut stopping-time filter. It does not force a coefficient crossing for an arbitrary seed or rule out nontrivial cycles.

Use the shortcut T(n)=n/2 for even n and (3n+1)/2 for odd n. Put α=log_3 2. A length-j parity word with o_t odd steps through time t has coefficient 3^{o_t}/2^t. Call j the first coefficient crossing when this coefficient is <1 for the first time; before j it is >1, since equality at positive t is impossible.

For j≥2 the last step is even, and a word exists exactly if floor(αj)=floor(α(j−1))+1. It necessarily ends with o=floor(αj). The edge case j=1 is just the even word with zero carry. Write 0≤i_1<⋯<i_o<j for the zero-based step indices of the odd bits. Then
```
T^j(n) = (n+s)/r,   r=2^j/3^o,   s=Σ_(l=1)^o 2^(i_l)/3^l.
```
Indeed the additive term introduced at an odd step is multiplied by 3 once for each later odd step in the numerator before division by 2^j.

## Sharp wordwise carry bound

T^j(n)<n exactly when n>s/(r−1). For a fixed possible crossing time j, both extreme carries are attained. The minimum puts all o odd steps before every even step, giving 1−(2/3)^o. The maximum is attained by the **unique lowest allowed staircase**: take o_t=floor(αt)+1 for 1≤t<j and o_j=o. A word with any smaller prefix count fails the no-earlier-crossing condition. Consequently this staircase makes every i_l as late as allowed, and positive monotonicity of the carry in every i_l proves the maximum. Taking the increments of the prefix staircase gives its exact value:
```
s_max(j) = 1/3 + Σ_(i=1)^(j−2) 1[{αi}≥1−α] 3^({αi}−2).
```
Thus one real-height threshold n>s_max/(r−1) rejects all parity rows for a fixed first coefficient crossing without computing each individual carry. This is sharp over words; it does not assert that an actual seed lies at the edge of that threshold. The limit of s_max(j)/j along eligible times is 1/(6 log 3), by equidistribution and integrating 3^(x−2) over [1−α,1]. This replaces the uniform j/3 carry budget by an exact staircase.

## Continued-fraction and residue repair

If a seed at that crossing still fails to descend, then log r≤r−1≤s_max/n, so
```
0 < α−o/j ≤ s_max/(n j log 3).
```
When n>2j s_max/log 3, the reduced numerator/denominator p/q=o/j is a lower continued-fraction convergent of α by Legendre's criterion. In this regime the strict prefix test at t<j is equivalently o_t/t>p/q. Indeed if o_t/t>p/q, the rational gap is ≥1/(qt) >1/(2j²), hence exceeds α−p/q; equality with p/q fails both tests. The admissible words are therefore exactly the strict rational ballot excursions with this endpoint. When gcd(o,j)=1, there are binom(j,o)/j: each cyclic rotation class has length j and exactly one start just after the unique minimum of its centered prefix sums.

Example j=8 has endpoint 5/8. The seven words select the least positive residues 39,79,95,123,175,199,219 modulo 256, using the usual triangular shortcut parity bijection (one odd/even bit fixes one more binary digit). The extremal word 11011010 has T^8(n)=(243n+319)/256, so even its threshold 319/13 is smaller than the smallest representative, 39. Every seed whose first coefficient crossing is at 8 actually descends at 8. The least-carry word is 11111000 with numerator carry 211.

The first-crossing analysis is distinct from the classical random-walk generating function for survival. Its asymptotic counting methods involve [Sparre Andersen](https://journals.msp.org/mscand/article/view/2916) and effective logarithmic-form bounds such as [Matveev](https://doi.org/10.1070/IM2000v064n06ABEH000314); the exact wordwise and convergent filter here does not require an explicit Baker constant.

## The carry is exactly an area

Put r_t=2^t/3^{o_t} and u_t=4T^t(n)+1. Both parity branches give u_(t+1)=(3^{epsilon_t}/2)(u_t+1), hence r_(t+1)u_(t+1)=r_t u_t+r_t. Summing gives
```
4s = Σ_(t<j) r_t + 1 − r_j.
```
At first crossing this gives s<j/4 because r_t≤1 before the crossing and r_j>1. More importantly the staircase maximizes every r_t at once. If a specific prefix has already been fixed, with O odd bits through time k, the exact maximal continuation for a feasible j has counts max(O,floor(αt)+1) for k≤t<j and the specified crossing endpoint; counts before k are held fixed. The least seed of that residue cylinder can then certify descent for the entire cylinder if it exceeds the resulting cutoff.

## Exact time cap through 20,000

For all eligible j≤20,000, compute the floor of s_max/(r−1) over the unique staircase using big integers. The largest is 12,483,181 at j=19,457. It suffices to check only seeds ≤12,483,181: every larger seed that first crosses within the time cap is covered without iterating its orbit. The direct scan found just the seed 1 failing descent at its first coefficient crossing. The latest crossing among the scanned seeds was 246 (seed 8,088,063). The largest intermediate shortcut iterate was 30,171,305,459,816, so the simple number arithmetic in the scan is exact.

```js
const K=20000, O=new Int32Array(K+1);
let Z=1n,A=1n,C=0n,o=0,cap=0n,kcap=0;
for(let j=1;j<=K;j++){
  const N=2n*Z;
  if(N>A){
    const p=C/(N-A);
    if(p>cap){cap=p;kcap=j;}
    C=3n*C+Z; A*=3n; o++;
  }
  Z=N; O[j]=o;
}
let largest=0,last=0,miss=0,maxN=0;
for(let n=1;n<=Number(cap);n++){
  let x=n,b=0,j=0;
  while(b>=O[j]){
    if(j++>=K)throw Error("never crossed");
    if(x%2){x=(3*x+1)/2;b++;}else x/=2;
    if(x>maxN)maxN=x;
  }
  if(j>largest){largest=j;last=n;}
  if(x>=n){if(n!==1)throw Error("miss");miss++;}
}
if(cap!==12483181n||kcap!==19457||largest!==246||last!==8088063||
   miss!==1||maxN!==30171305459816)throw Error("replay");
```
This is a time-limited statement for all heights, not a proof that all seeds have finite coefficient stopping time.
