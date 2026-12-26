# Primitive longer-rival heads in the ordinary Collatz receipt guard

26 December 2026. The [online proportional-depth ancestor DAG](https://github.com/eliottcassidy2000/each-problem/commit/8c807d696363dc9dce9dc1f1ad93ddeccde3cc40) retains all strict smaller rivals with at most the forward odd count. A further odd-depth search can be normalized sharply: **a genuinely new strict-multiplier rival at extra depth h is required only at the upper cost boundary, and except h=1 only at the two-step jumps of floor(h log2 3).** In particular extra odd depth 3 adds no new strict exclusions beyond depths 1,2 for a fixed forward horizon. The statement is about eventual affine comparison on an ordinary positive integer cylinder; equality of multipliers and finite small-integer corrections are separate.

## 1. Split the two clocks

Use the shortcut map x->x/2 on even x, (3x+1)/2 on odd x. A forward receipt of B shortcuts and a odd operations is y=(3^a n+c)/2^B. An alternative inverse word with exactly a odd operations and total cost B+d ends at X, with
```
X=2^d n+delta,  delta=(2^d c-c')/3^a,
```
where c' is its forward intercept. On the original dyadic cylinder the alternative suffix is integral iff the displayed delta is integral and its start lies on the appropriate dyadic parity cylinder. If an alternative a-odd suffix has d<0, its strict multiplier already rejects the original start for all sufficiently large positive members of that cylinder; assume the full ancestor guard has passed, so d>=0.

Read the additional h odd inverse steps backwards from X, each exponent e_i>=1. Set E_j=sum_(i<=j)e_i and A_0=0, A_j=2^(e_j) A_(j-1)+3^(j-1). The jth predecessor equals
```
Z_j=(2^E_j X-A_j)/3^j.
```
It is a valid integer along the indicated inverse operations iff X=A_j 2^(-E_j) mod 3^j (all earlier divisibility conditions follow by reducing this equation backwards). Sufficiently large positive X gives positive predecessors; each odd preimage is odd and the specified intervening even steps are literal.

The strict multiplier of Z_j relative to n is below one iff
```
d+E_j < j alpha, alpha=log2 3.
```
Thus every strict longer rival can be truncated to the first j=h at which this inequality holds: that literal intermediate predecessor reaches the same y with exactly a+h odd operations and cost B+d+E_h. It is smaller than n for all sufficiently large n on the marked lane, even though its intercept may differ. This is a first passage on a growing additive clock, not a comparison of unrelated inverse paths. A shorter count with a different suffix may independently reject first.

## 2. Exact boundary and omitted depths

Let b_j=floor(j alpha), computed by comparing integer powers 2^b to 3^j. For j>=1 the powers cannot be equal. At a first crossing h,
```
d+E_j >= b_j+1  (1<=j<h),   d+E_h<=b_h.
```
For h>1, subtract the h-1 lower bound and use e_h>=1. The integer b_h-b_(h-1) is either one or two. A first crossing requires it to be two, and forces **e_h=1 and d+E_h=b_h**. For h=1, the sole possibility is d=0,e_1=1, also on the boundary. Consequently the only necessary new extra depths are
```
1 and h>=2 with floor(h(alpha-1))>floor((h-1)(alpha-1)).
```
The first are 1,2,4,6,7,9,11,12,14,16,18,19. There is no primitive strict crossing at h=3 or h=5, independent of the rival's earlier suffix, the original B, or the number of odds a. Every h=3 strict competitor already contains an a+1 or a+2 strict competitor, unless the a-odd suffix itself already rejects. Also **all off-boundary total costs B+s with s<b_h are unnecessary at the primitive depth h** (though useful as witnesses of an earlier truncation). This refinement reduces the longer-rival word inventory beyond simply testing h<=s<h alpha.

Write e_i=1+g_i, g_i>=0, and beta=alpha-1. At a permitted h>1 all primitive head words for a fixed debt d are exactly the constrained compositions
```
sum g_i = floor(h beta)-d;
d+sum_(i<=j)g_i >= floor(j beta)+1 for 1<=j<h;
g_h=0.
```
The number can be computed by an exact prefix-sum dynamic program in O(h^2) arithmetic operations: keep the partial cumulative E_j, sum previous entries of smaller E, and discard early crossing indices. No enumeration of the exponentially long forward dyadic tree or precomputed 3^a array is required for this head inventory.

## 3. Exact ternary lanes and a uniform exponential price

On each compatible alternative suffix with a fixed d,delta, a primitive head word imposes
```
n = 2^(-d) (A_h*2^(-E_h)-delta) mod 3^h.
```
This is the single marked residue needed in addition to the original dyadic cylinder. The slope is already decided, so affine corrections determine the finite lower cutoff, not the asymptotic sign. Different heads can in principle select the same lane. Do not assume residue independence or injectivity at all h.

A useful nested law is obtained by reducing e_1 by one and raising d by one: whenever e_1>=2 the full sequence d+E_j is unchanged. A_h is unchanged (it depends only on exponents after e_1), while E_h decreases by one, so the marked residue of X doubles mod 3^h. Conversely every word at debt d+1 lifts uniquely to such a word at debt d. In particular at h>1, all d=0 words have e_1>=2, giving a bijection to debt 1. This explains exactly the equal counts for the first two debt columns, including their lane dilation.

There are at most binom(floor(h alpha)-d-1,h-1) primitive heads when E_h>=h. Uniformly in d>=0 this is bounded above by binom(floor(8h/5),h), since alpha<8/5 follows from 3^5<2^8. The entropy binomial bound gives
```
# primitive lanes / 3^h <= [8^8/(3^8*5^5)]^(h/5).
```
Indeed 8^8=16,777,216 < 3^8*5^5=20,503,125. This bound is for a **fixed marked suffix** and uniform ternary lane, not for a union over exponentially many alternative suffixes or for the density of actual ordinary trajectories. It is an exact exponential upper tail without an independence assumption among different heads.

## 4. Exact small inventories

Exact affine enumeration for all h<=20 and debts 0 through min(4,floor(h beta)), with independent counting DP, produced 6,550,706 primitive exponent words across 50 nonempty (h,d) bins. Within each tested bin the ternary inverse residue was distinct for every word. This is a finite observation, not a general injectivity theorem.

|h|d=0|d=1|d=2|d=3|d=4|
|--:|--:|--:|--:|--:|--:|
|1|1|0|0|0|0|
|2|1|1|0|0|0|
|3|0|0|0|0|0|
|4|2|2|1|0|0|
|6|7|7|4|1|0|
|7|30|30|18|6|1|
|9|113|113|70|27|7|
|11|525|525|331|137|42|
|12|2652|2652|1691|730|245|
|14|11433|11433|7361|3289|1183|
|16|58040|58040|37617|17194|6461|
|18|312455|312455|203505|94555|36638|
|19|1741350|1741350|1138469|535588|212318|

For comparison with the two-extra-odd mechanism, take X=2n+3 (d=1). At h=2 the only primitive head is (1,1), giving Z=(8n+7)/9 on n=7 mod 9. Adding a third cost-one inverse gives Z3=(16n+5)/27 on n=25 mod 27, a subset of that same lane, so it is not a genuinely new exclusion. This is a literal arithmetic example of the omitted h=3 result. At d=2 the minimum viable primitive depth is h=4, all unit exponents; e.g. X=4n+delta requires n in one mod-81 lane, not automatically a viable alternative suffix.

Standalone integer replay:
```js

function prim(h,d){
 const p=Array.from({length:h+1},(_,i)=>3n**BigInt(i)),B=Array.from({length:h+1},(_,i)=>{let j=0,b=1n;while(b*2n<=p[i]){b*=2n;j++}return j});
 const E=B[h]-d;
 if(E<h)return {h,d,count:0,distinct:0,max:0};
 let bank=new Map(),count=0;const m=p[h],inv2=(m+1n)/2n;
 let inv=1n;for(let j=0;j<E;j++)inv=inv*inv2%m;
 function dfs(j,s,c){
  if(j===h){if(s+d>B[h]||s!==E&&h>1)throw Error("final");let z=c*inv%m;if(h===1&&s!==E){let a=1n;for(let i=0;i<s;i++)a=a*inv2%m;z=c*a%m;}bank.set(z,(bank.get(z)||0)+1);count++;return;}
  let remain=h-j-1;
  for(let e=1;e<=E-s-remain;e++){
   let s2=s+e;if(j+1<h&&d+s2<=B[j+1])continue;if(j+1===h&&h>1&&s2!==E)continue;
   dfs(j+1,s2,((1n<<BigInt(e))*c+p[j])%m);
  }
 }
 dfs(0,0,0n);return {h,d,count,distinct:bank.size,max:bank.size?[...bank.values()].reduce((a,b)=>Math.max(a,b),0):0};
}

let total=0,bins=0;
for(let h=1;h<=20;h++)for(let d=0;d<=4;d++){
 let r=prim(h,d);if(!r.count)continue;
 let F=Array.from({length:h+1},(_,j)=>{let e=0;while((2n<<BigInt(e))<=3n**BigInt(j))e++;return e});
 let E=F[h]-d,dp=Array(E+1).fill(0);dp[0]=1;
 for(let j=1;j<=h;j++){let ndp=Array(E+1).fill(0),pref=0;for(let s=1;s<=E;s++){pref+=dp[s-1];if(j===h||s+d>F[j])ndp[s]=pref;}dp=ndp}
 if(dp.reduce((a,b)=>a+b,0)!==r.count||r.distinct!==r.count)throw Error("replay");
 total+=r.count;bins++;console.log(r);
}
if(total!==6550706||bins!==50)throw Error("totals");
```

## 5. Archive connection and remaining test

The [all-m fresh-rival boundary on negative-cycle rails](https://github.com/eliottcassidy2000/math/commit/bc7bccf0ab03b9c5409fba2668e6dc69fb50bb6d) likewise keeps the accumulated inverse exponent and the exact integer intercept separately, with all-unit exponents at a specially minimized boundary. That uniform all-positive-parameter theorem relies on the negative rail and a quantitative two-log bound. The present ordinary parity-cylinder theorem instead uses a first strict-multiplier passage without that uniform finite-height claim. The [named doubling clock](https://github.com/eliottcassidy2000/math/commit/8b4a342db5b4ec5cde403b62614ad08a62505e47) and [precision floor](https://github.com/eliottcassidy2000/math/commit/803502f32ea152c074e3b19245ef8b936f22d0ef) motivate retaining the additional trits instead of merging them into the forward seed address.

The natural next test is to apply the primitive-head filter to the bounded-carry suffix compiler, testing only boundary cost at permitted extra odd depths, then quantify the union over named alternative suffixes. The missing step is still a pointwise descent or a universal exclusion of all survivors. Neither ordinary Collatz nor Gilbreath is proved.
