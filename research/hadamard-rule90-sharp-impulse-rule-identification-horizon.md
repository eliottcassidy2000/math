# Sharp time to identify the Rule 90 impulse orbit at any radius

The [archived Gilbreath wall dictionary](https://github.com/eliottcassidy2000/math/blob/adb5db39dab6632fb926b55450458636ca81e9e6/research/gilbreath_wall_profiles_pascal_language_exact_dictionary_and_dyadic_horizon_20261214.md) uses the classical Allouche–Berthé count for contiguous factors of binary Pascal rows, D(n)=n²−n+2 (including zero padding). Its sharp physical gate bound concerns **vertical** columns at dyadic widths. Here we give the exact last *first birth along horizontal rows* for **every** width, and apply it to Rule 90 on its one public impulse. This sharpens the [arbitrary-seed dyadic upper bound](https://github.com/eliottcassidy2000/math/blob/bf36bff4cd5a353479f63f81c0b168b5d89bf04d/research/rule90-arbitrary-window-pattern-universal-dyadic-cutoff.md) in the singleton sector.

Let H(n) be the latest first birth row of any n-bit factor of a zero-extended Pascal row modulo 2. Let K(n) be the corresponding maximum after excluding the two constants and the two singletons at an end. Set H(1,2,3)=(0,1,3), K(1,2,3)=(-1,-1,2), where -1 denotes an empty family. For n≥4 put a=ceil(n/2), b=floor(n/2)+1. Then
```
K(n) = max( 2H(a), 2K(b)+1 )
H(n) = max( K(n), next_power_of_two_at_least(n) - 1 ).
```

## Why the maxima are exact

Lucas gives even rows by insertion of zeros and odd rows by duplication of every bit. Each operation has two spatial phases with unique source windows within each phase. The possible source widths for insertion are floor(n/2) and ceil(n/2), or both n/2 at even n. For duplication the largest is b. The insertion phases share exactly zero. The duplication phases share exactly the two constants, since equalities of full pairs in the two phases together equate all consecutive symbols. A word in both the insertion and duplication charts must be zero or a singleton at an end: a full duplicated pair must be 00, and the remaining ends, when both present, have opposite phase.

Therefore every nonexcluded word has exactly one chart and must be born at twice the parent's first row (insertion) or twice it plus one (duplication). Under insertion the only excluded images that can be hit are zero and a singleton at an end. Those inputs have first time zero, so none attains H(a)≥1. Thus the longest insertion source yields exactly 2H(a), which also bounds the shorter source by monotonicity of H.

Under duplication, an excluded source either gives an excluded child or is an endpoint singleton and gives a child born by row 1. Every nonexcluded source gives a nonexcluded child. The value K is monotone by extending a nonexcluded factor by one cell: it stays nonconstant, and any single one it contains that was not at an end remains interior. So the largest duplication source yields exactly 2K(b)+1, at least 5 for n≥4. This closes the first recurrence. The remaining excluded words are zero and edge singletons, born at 0, and the all-one factor, born at the smallest 2^j−1≥n−1. Indeed an all-one run in a Pascal row has length at most the power of two given by the trailing ones of the row index; this upper bound is attained, by Lucas, starting at the first column.

## Exactly which radius-r rules the impulse can distinguish

Every actual spatial row of Rule 90 from the impulse is a Pascal row spread across one parity rail. Thus a window of length 2r+1 for r≥1 shows one of two zero-insertion phases, with source widths r and r+1, sharing only the all-zero word. It exposes exactly
```
D(r)+D(r+1)-1 = 2r²+3
```
of the 2^(2r+1) truth-table entries, and the last first exposure is precisely H(r+1). Therefore exactly 2^(2^(2r+1)−2r²−3) radius-r binary rules agree forever with Rule 90 on the impulse. Every other rule first disagrees by update H(r+1)+1, sharply: toggle only a word first exposed at the final time. For the usual radius 1 this recovers eight rules and last split at update 2. At radius 5 there are 53 exposed entries, with last split exactly at update 12; at radius 26 there are 1,355 exposed entries, with last split at update 56.

Only a bounded number of neighboring widths occurs at each halving level, so memoized evaluation takes O(log r) recurrence steps. The partial Boolean dictionary here is exact for horizontal observation of the public impulse: it does not control a stationary center or activate the actual prime-gap Gilbreath gate.

## Replay

```js
function maxTimes(nmax, tmax){let p=1n;let seen=Array.from({length:nmax+1},()=>new Map());for(let t=0;t<=tmax;t++){for(let n=1;n<=nmax;n++){let q=p<<BigInt(n),m=(1n<<BigInt(n))-1n;for(let j=0;j<t+2*n;j++,q>>=1n){const z=q&m;if(!seen[n].has(z))seen[n].set(z,t)}}p^=p<<1n}return seen.map((m,i)=>{let k=-1,c=-1;for(let [p,t] of m){c=Math.max(c,t);if(i>0&&p!==0n&&p!==1n&&p!==(1n<<BigInt(i-1))&&p!==((1n<<BigInt(i))-1n))k=Math.max(k,t);}return [i,m.size,c,k]})}
const values=maxTimes(64,255), K=[-1,-1,-1,2], H=[0,0,1,3];
for(let n=4;n<=64;n++){
  const a=Math.ceil(n/2), b=Math.floor(n/2)+1;
  K[n]=Math.max(2*H[a],2*K[b]+1);
  H[n]=Math.max(K[n],2**Math.ceil(Math.log2(n))-1);
}
for(const [n,count,start,kernel] of values.slice(1))
  if(count!==n*n-n+2||start!==H[n]||kernel!==K[n])throw Error(n);
```
