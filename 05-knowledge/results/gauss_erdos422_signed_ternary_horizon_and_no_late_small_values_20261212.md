# Erdős #422: an exact conditional ternary cutoff and unconditional small no-returns

December 12, 2026. [Erdős #422](https://www.erdosproblems.com/422) asks whether the Hofstadter Q sequence omits infinitely many positive integers. Its global existence is itself a separate question, as in the [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/422.lean). This note gives two different results: an unconditional exact no-return theorem through value 5, and a conditional finite horizon for every target, with an explicit binary-to-balanced-ternary dictionary. Neither supplies infinitely many permanent holes unconditionally.

Write Q(1)=Q(2)=1 and Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)). A defined prefix means every address referenced is positive and earlier than the term being defined.

## Unconditional: values 1 through 5 have no later preimages

Their exact preimage lists in any defined prefix, truncated if necessary, are
```
     1: (1,2)    2: (3)    3: (4,5)    4: (6)    5: (7,8).
```
Every j before the last term of a defined prefix satisfies Q(j)≤j: the term j+1 needs the positive address j+1−Q(j). Every term from 3 on is a sum of two positives, giving the first list.

At a proposed late preimage n, put a=n−Q(n−1), b=n−Q(n−2). Then b≥2. Apply the recurrence at n−1, bounding its other summand by its own address, to get
```
            Q(n−3) ≤ a + Q(b−1) − 1.
```
For the first late 2, both children have value 1, so a≤2 and b=2, forcing Q(n−3)≤2, impossible after the initial cases. For the first late 3 the child values are 1 and 2 in some order, and the known preimages give Q(n−3)≤3, again impossible beyond the initial cases. The first fourteen entries, directly from the recurrence, are 1,1,2,3,3,4,5,5,6,6,6,8,8,8.

For the first late 4 after this checked prefix, every child pair other than (a,b)=(5,2) makes the right-hand bound at most 4, using the already settled first three values. At (5,2) it forces Q(n−3)=5, Q(n−2)=n−2, and Q(n−6)=n−6 from the recurrence at n−1. Put a'=(n−3)−Q(n−4), b'=(n−3)−Q(n−5). Their Q-values sum to 5, so each address is at most 6 by the known preimages and the first-late-4 assumption. But Q(n−2)=Q(n−7)+Q(a'+1) forces Q(a'+1)≥5; hence a'=6. The other child has Q(b')=1 and b'≥2, so b'=2. Thus Q(n−5)=n−5 and Q(n−6)=n−6 are adjacent diagonal hits. Their next output Q(n−4) is 2. This contradicts Q(n−4)=n−9 unless n=11, already checked.

For the first late 5 the only allowed child pair with a+Q(b−1)−1>5 is (6,2). Thus Q(n−3)=6, Q(n−2)=n−2, and Q(n−7)=n−7. Now a',b'≤8 since their Q-values sum to 6, and Q(n−2)=Q(n−8)+Q(a'+1) forces Q(a'+1)≥6; hence a'=8 and Q(n−8)=n−8. Again b'=2. The hits at n−8,n−7 force Q(n−6)=2, and Q(n−5)=n−5 then gives Q(n−4)=1+Q(n−6)=3. But a'=8 gives Q(n−4)=n−11, forcing n=14, already checked.

These are exact finite-prefix proofs; no global upper bound or extrapolation enters this part.

## Conditional: a binary-to-balanced-ternary search horizon

Suppose the cap 3Q(j)≤2j+1 holds up to the addresses defining a term (a global cap is not proved here). Its two child addresses are at least ceil((n+1)/3) and ceil((n+3)/3). Define a monotone lower envelope L(1)=L(2)=1 and
```
     L(n)=L(ceil((n+1)/3))+L(ceil((n+3)/3)), n≥3.
```
Both arguments are earlier, and monotonicity follows inductively since both are nondecreasing (check the initial step at n=2). Iterating Q≥L proves the lower envelope as long as the cap has held at all previous indices. If a defined prefix has satisfied this cap, it can always take its next step: the upper bound keeps the next addresses positive. Hence any first undefined term must follow a cap violation.

Let D(n)=L(n+1)−L(n). The three residues of n give D(3k)=D(k+1), D(3k+1)=0 and D(3k+2)=D(k+1), for n≥3, with D(2)=1. In the coordinate v=n−1 the remainders of this recursion are the balanced-ternary digits −1,0,1. Thus D(n)=1 exactly when n−1 has *no zero digit in balanced ternary*, and otherwise D(n)=0.

The mth positive integer with no zero balanced-ternary digit is j(m): take the expansion of m in binary and replace its 0 and 1 digits by −1 and +1 in base three (keep the leading 1 as +1). Within each length the resulting values are strictly increasing in the binary order, and all shorter lengths precede all longer ones. Therefore the first n with L(n)>m is exactly j(m)+2. A target value m can occur only at n≤j(m)+1 **unless the cap has already failed**. For example the conditional horizons for 7 and 13 are 14 and 35.

## Finite census and its limit

At the verified cutoff 2^23, all m≤38,399 have had their ternary horizons tested. There are 5,391 unvisited values in that range, starting with 7, 13, 15, 18, 27, 29, 34, 36, 49, and 51. Each is either a permanent omission or requires a later violation of the cap before it can reappear. No assertion is made here that the cap is global, or that the number of such holes grows without bound.

One additional exact equivalence gives an alternative target. For a total Q, Q(n) tends to infinity iff the larger of n−1−Q(n−1) and n−2−Q(n−2) tends to infinity. If this larger deficiency stays bounded along a subsequence, both parent indices stay bounded there and so do the outputs. Conversely, pick the least value with infinitely many preimages if Q does not tend to infinity. Both children in each of its infinitely many representations take only strictly smaller values, all of whose preimages lie in a finite set. The two deficiencies are then bounded along those terms. This is a marked two-address criterion, not a control on later visits yet.

```js
const lim=1<<23;
const Q=new Uint32Array(lim+1), seen=new Uint8Array(lim+1);
Q[1]=Q[2]=1;seen[1]=1;const last=new Uint32Array(lim+1);last[1]=2;
for(let n=3;n<=lim;n++){
 const a=n-Q[n-1],b=n-Q[n-2];if(Math.min(a,b)<1)throw Error("undefined");
 const q=Q[n]=Q[a]+Q[b];if(3*q>2*n+1)throw Error("cap");seen[q]=1;last[q]=n;
}
function j(m){let w=0,p=1;while(m){w+=p*((m&1)?1:-1);m>>>=1;p*=3;}return w;}
let M=1;while(j(M+1)+1<=lim)M++;
const G=[],tail=[];
for(let m=1;m<=M;m++)if(last[m]>j(m)+1)throw Error('outside ternary horizon');
for(let m=1;m<=M;m++)if(!seen[m]){if(G.length<28)G.push(m);tail.push(m);}
if(M!==38399||tail.length!==5391)throw Error('census');
console.log({lim,M,G,holes:tail.length,last:tail.slice(-12)});

```
