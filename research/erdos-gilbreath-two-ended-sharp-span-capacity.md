# Two-ended Gilbreath: exact joint endpoint-span capacity at arbitrary cap

2026-12-23. Combine [Parmenides' one-endpoint suffix-debt test](https://github.com/eliottcassidy2000/abstract-structures/blob/6d4bbb2bbc7587ae56b76bdaff193720e65a859f/frontier/gilbreath-upper-cold-interval-suffix-debt.md), [his parity-interval endpoint repair](https://github.com/eliottcassidy2000/abstract-structures/blob/146dfca9a9025e0d47884b6815323e0b01bc1a06/frontier/gilbreath-exact-parity-interval-endpoint-repair.md) and [Hardy's correlated prefix transport](https://github.com/eliottcassidy2000/math/commit/6b8bb2cf9b019babc2e8b6b4f8ba6c6bd5b31c47). Retain one ordinary TOTAL span for the two uncertain endpoints, rather than their two separate intervals or even their parities.

## Theorem (sharp two-end total at any cap)

Fix an arbitrary nonnegative integer interior tape. Its left and right difference diagonals define two maps A(x),B(y) by successively applying x -> |x-c| in base-to-apex order. Their diagonal sums are a,b. The apex of the full tape (x, interior, y) is |A(x)-B(y)|, since each penultimate cell depends on just one endpoint and the shared fixed interior.

Fix integer T>=1. Suppose A maps all positive integers from 1 to a+T into [0,T], and B maps 1 to b+T into [0,T] (the entire intervals, not just their endpoints). Then the maximum sum that certifies the apex <=T for EVERY positive endpoint redistribution is exactly
    S* = min(a+T+1+B(1), b+T+1+A(1)).
More precisely, for EVERY integer S>=2, all x,y>=1 with x+y=S pass if and only if S<=S*. There are no isolated safe sums above this cutoff. No sign-chamber assumption, separate endpoint parity observation, or independence of the endpoints is needed.

Proof. Each diagonal map is 1-Lipschitz and on x>=a respectively y>=b is exactly x-a or y-b, by successive subtraction. If A(x)-B(y)>T, then A(x)>T, forcing x>a+T and hence x-a>T+B(y). Thus the first possible integer x is a+T+B(y)+1. But the function y+B(y) is nondecreasing by 1-Lipschitzness: it has minimum 1+B(1). Therefore any such failure needs S>=a+T+2+B(1). This bound is attained by y=1 and x=S-1, and remains a failure for every larger sum. The opposite sign gives the swapped bound. Taking the smaller proves the theorem.

When T=1, parity gives A(1)=(a+1) mod2 and B(1)=(b+1) mod2. In that case the safe region has an exact formula for the apex itself on each total S: the apex is (S+a+b) mod2. Even though the two endpoints can have opposite parities or exchange them, the shared total is enough. An upper bound S<=S* suffices for magnitude <=1 without knowing that parity.

## Easy sufficient tests for the premise

1. The single-endpoint suffix-debt condition max_i(c_i-sum_{j>i}c_j)<=T certifies the entire [0,sum c+T] interval, by reverse pulling [0,T] back through the folds. Alternatively the range of the forward integer interval [1,sum c+T] is exact under each fold, so the test can include the positive-input exceptions to the suffix-debt certificate.
2. A useful independent sufficient condition: suppose the last part of the diagonal is binary and contains s ones, while the earlier portion has maximum c=M. If s+T>=M then the premise holds. Until the first subtraction passes zero, the running value is x minus the consumed sum. After it passes zero, every remaining value stays <=M until the binary suffix. Consequently for x<=the early sum the early output is at most M. Beyond that early sum the early output is exactly x minus that sum. Applying the binary suffix, which is the map |x-1| repeated s times (zeros are identities), gives <=T exactly up to total diagonal sum+T, since T>=1. In particular the premise holds automatically on both sides of every fixed binary interior tape.

This is a two-ended capacity law: a *single* scalar cap on their sum can protect every redistribution, including enormous deviations from either individual genuine prime gap. It is not the assertion that all genuine prime interiors satisfy these premises forever. Once Hardy's shared cold seed has been certified, the binary-interior version can be used without reading a sign diagram.

## Actual leading-prime replay

From prime 3 through the 30,000th half-gap (prime 350411), the joint test covers ALL 29,999 prefixes of length at least two, and the first half-gap is 1 directly. The two endpoint maps satisfy the premise for every tested interior. The left suffix debt never exceeds 1; the right never exceeds 1 except at length9, where the debt is 2 but the positive-input range still passes (right diagonal 3,1,0,...,0). The actual endpoint sum lies within the sharp bound on every prefix. This is a family of certificates with different fixed interiors, not a simultaneous uncertainty claim about a common missing-data tape. In 26,577 prefixes there are at least two distinct possible positive endpoint redistributions at the actual total.

|half-gap count|prime|actual endpoint sum|sharp safe total S*|
|---:|---:|---:|---:|
|2|7|2|3|
|9|31|2|5|
|10|37|4|5|
|100|557|6|44|
|1,000|7933|4|469|
|10,000|104759|9|4877|
|30,000|350411|16|14842|

Starting at length100, the minimum safety-ratio S*/actual sum is 98/18=5.444... at length216, ending at prime1361. Thus all these prefixes permit *both endpoint gaps* to be redistributed by more than a factor five in their total bound, and the late bounds reach thousands. At S*+1 an explicit failure is obtained by choosing the protecting endpoint to be 1 and allocating the rest to the other endpoint. Independently checked the arbitrary-T theorem on 2,302 qualifying randomized diagonal pairs out of 10,000, enumerating every positive split for sums through S*+4.

Exact replay using O(N) storage (quadratic time for the full online right-diagonal scan):
```js
const N=30000,P=400000,is=new Uint8Array(P+1).fill(1);is[0]=is[1]=0;
for(let p=2;p*p<=P;p++)if(is[p])for(let j=p*p;j<=P;j+=p)is[j]=0;
let pr=[];for(let p=3;p<=P&&pr.length<N+1;p+=2)if(is[p])pr.push(p);
let gaps=pr.slice(1).map((v,i)=>(v-pr[i])/2);
if(gaps.length!==N)throw Error("sieve length");
let old=new Int32Array(N),next=new Int32Array(N),len=0,left=[],SL=0,DL=-Infinity;
function check(C,l,S){
 let a=1,b=S+1;for(let j=0;j<l;j++){
   let c=C[j],u=Math.max(Math.abs(a-c),Math.abs(b-c));
   a=c<a?a-c:c>b?c-b:0;b=u;
 }
 return b<=1;
}
let certified=0,exceptions=[],nontriv=0,minRatio=Infinity,minimum=null;
for(let n=2;n<=N;n++){
 let sum=0,D=-Infinity;
 for(let j=len-1;j>=0;j--){D=Math.max(D,old[j]-sum);sum+=old[j]}
 if(D>1||DL>1)exceptions.push([n,D,DL]);
 if(!(DL<=1||check(left,left.length,SL))||!(D<=1||check(old,len,sum)))throw Error("premise "+n);
 let bound=Math.min(SL+1+(sum%2?1:2),sum+1+(SL%2?1:2));
 let actual=gaps[n-1]+1;
 if(actual>bound)throw Error("span "+n);
 certified++;if(actual>2)nontriv++;
 if(n>=100&&bound/actual<minRatio){minRatio=bound/actual;minimum=[n,pr[n],actual,bound]}
 if([2,9,10,100,1000,10000,30000].includes(n))console.log(n,pr[n],actual,bound);
 next[0]=gaps[n-1];for(let j=0;j<len;j++)next[j+1]=Math.abs(next[j]-old[j]);
 len++;let tmp=old;old=next;next=tmp;let c=old[len-1];left.push(c);DL=Math.max(DL-c,c);SL+=c;
}
console.log({certified,exceptions,nontriv,minimum});
```

Historical joins:
- [July mirror pairing and no-wrap theorem](https://github.com/eliottcassidy2000/math/commit/acb92c9d97cd27b1a19c8e57503d467cb93aeffc): named opposing boundaries and a first no-wrap threshold replace an approximation. Here the opposing endpoint fold maps must remain separate until their exact sum bound is compared.
- [July Lean interval-peeling semantics](https://github.com/eliottcassidy2000/math/commit/0ca010f04752fbfe9a42110ba66af47d3dc93f80): preserving region membership matters more than a pointwise sampled score. Here the full positive endpoint interval has an exact image under ordered folds.
- [July coprime interval versus sparse return support](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11): contiguous support differs from sparse admissible addresses. Here 1-Lipschitzness fills the entire possible sum interval up to a sharp boundary; unsafe sums persist after it. We use this as a structural analogy, not a transfer of the DvdK argument.

Remaining proof obligation: force both diagonal conditions and the endpoint-sum inequality uniformly for consecutive primes, or combine with a separately certified interior seed. These finite results alone do not prove infinite Gilbreath.
