# Exact integer ranges of the first three isolated wall pulses

Start with the [archived marked K4 contact/reset chart](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md) and [perpendicular cancellation ledger](https://github.com/eliottcassidy2000/math/blob/b06b8ede5ec8bdcf8f8147871a726508aa580343/research/gilbreath_perpendicular_staircase_exact_cancellation_20261213.md). The former computes the binary answer but leaves the height undecided; the latter gives the sharp all-plus height bound but not the intervening realizable values. Here is the exact range for the first three pulse positions.

Let X(t+1,j)=|X(t,j+1)-X(t,j)| on nonnegative integers. Prescribe the entire left column X(t,0)=1[t=k]. For k=0,1,2, the possible values at X(0,n) are **all nonnegative integers congruent to binom(n,k) modulo 2 and at most binom(n,k)**. This is a theorem about unrestricted integer difference arrays, not the prime array. One can translate the origin of time to use it on an isolated pulse with two preceding ticks.

## Proof

In the inverse direction, X(t,j+1) can be a+b or a-b (the latter only if nonnegative), where a=X(t,j) and b=X(t+1,j). Modulo two these agree, so the marked K4 reads the common parity. The all-plus inverse bounds every value by binom(n,k). For k=0 the row is constant 1; for k=1 the row starts at 0 and walks with steps ±1 without crossing 0.

For k=2 put h_j=X(1,j). Row 2 is constant 1, so h is a nonnegative unit-step walk from 0. Row 0 is a walk starting at 0 with signed steps h_0,...,h_(n-1). Set L=floor(n/2). The alternating h=0,1,0,1,... gives L nonzero unit steps in row 0, hence every endpoint from L mod 2 to L by twos. With all-plus signs at row 0, the endpoint is instead the area under h, i.e. sum of its heights. Start h at the alternating walk. Take the rightmost down-step. If it is not last, swap it with the up-step that follows. If it is last, flip it up. Each operation raises the sum of heights by exactly 2, preserves nonnegativity, and ends eventually at the all-up walk. This gives all values from L to binom(n,2) by twos. The cases n<2 are directly zero for k=2 and the bounds above handle k=0,1. Extend the walks by plus signs indefinitely to get full infinite arrays.

## What the marks buy

The very same complete wall has completions with all possible apex values in its parity class; at n=4, for example, these are 0,2,4,6. Even an exact binary wall is compatible with unbounded quadratic orange heights two time layers before its pulse in the inverse chart. Neither the wall nor a parity-only tournament distinguishes these completions. The marked ± choices do, and there is a concrete area interpretation for the cost: one down-up to up-down exchange of the upper walk changes the lower apex by 2. This is the Ferrers area mechanism rather than a numerical resemblance. It separates what it would take to prove the red wall from what it would take to prove an orange cap.

## Constructive replay

JavaScript, 86,097 constructions for widths 2 through 100; each checks the actual absolute-difference recurrence and resulting apex. The range theorem uses the independent parity/envelope bound, so the replay need not enumerate all possible lifts.

```js
function pulse(n,k,target){const M=k===2?n*(n-1)/2:k===1?n:1;if(target<0||target>M||(target^M)&1)throw Error("range");
const a=Array.from({length:k+1},()=>Array(n+1).fill(0));a[k].fill(1);
if(k===0)return a;
if(k===1){for(let j=1;j<=n;j++)a[0][j]=j<=target?j:target+((j-target)&1);return a}
const L=Math.floor(n/2);
if(target<=L){for(let j=1;j<=n;j++){a[1][j]=j%2;const m=Math.floor(j/2);a[0][j]=m<=target?m:target+((m-target)&1);}return a;}
const s=Array.from({length:n-1},(_,j)=>1-2*(j&1));let v=L;
while(v<target){const j=s.lastIndexOf(-1);if(j===s.length-1)s[j]=1;else [s[j],s[j+1]]=[s[j+1],s[j]];v+=2}
for(let j=1;j<n;j++)a[1][j]=a[1][j-1]+s[j-1];a[1][n]=a[1][n-1]+1;
for(let j=1;j<=n;j++)a[0][j]=a[0][j-1]+a[1][j-1];
return a;
}
let tests=0;for(let n=2;n<=100;n++)for(let k=0;k<=2;k++){const M=k===2?n*(n-1)/2:k===1?n:1;for(let target=M%2;target<=M;target+=2){const a=pulse(n,k,target);if(a[0][n]!==target)throw Error("target");for(let t=0;t<=k;t++)for(let j=0;j<n;j++)if(a[t][j]<0||Math.abs(a[t][j+1]-a[t][j])!==(a[t+1]?.[j]??0))throw Error("recurrence");tests++;}}
console.log(tests);

```
