# An adaptive Gilbreath barrier with exact Pascal reopening

The [fixed-barrier ten-million test](https://github.com/eliottcassidy2000/math/blob/28ecfa7a98e7425fe845baab6fba711bcae3da3b/research/gilbreath-binary-edge-barrier-midpoint-through-ten-million.md) certified the actual right apex and both trial apices. A [bounded-cluster obstruction](https://github.com/eliottcassidy2000/each-problem/blob/babee4e7f4f100bd87035d9243687be852af33b7/gilbreath/two-parity-representatives-actual-prefix-census.md) makes clear why a fixed depth is not the goal. Here the active barrier may move both ways. When it has to deepen, the discarded part of the **previous** row can be reopened exactly using just the stored parity of the half-gaps. This is an exact verifier that has no preset depth cutoff.

**Finite check.** At all 3,001,132 prime endpoints from 5 through 50,000,000, the actual Gilbreath apex is 1, and appending the two trial full gaps 0 and 2 also gives apex 1. The last prime is 49,999,991. The deepest needed barrier was 164, at 20,831,711, but the adaptive verifier computed only 66,977,840 shallow cells (22.318 per endpoint). It performed 2,143,421 tail recoveries; an individual recovery can use more than one parity lookup. The independent fixed-cutoff-192 calculation agreed, with last nonbinary even entry at depth 161, first at 17,051,981, and last uncooled midpoint at depth 163, first at 20,831,711. In this range 164 is the sharp uniform cutoff for this barrier invariant, not a universal constant.

## Reopening the tail

Number rows by n consecutive odd-prime gaps after the prefix 2,3, so row n has n even entries, in half units. Write these entries as E(n,j), starting at j=1, and write g_n=E(n,1) mod 2. The recurrence for j<n is

    E(n,j+1)=|E(n,j)−E(n−1,j)|.

Modulo two this is Rule 90 in the skew coordinates. Iteration and Pascal parity give, for 1≤j≤n,

    E(n,j) mod 2 = XOR_{s a bit-submask of j−1} g_(n−s).

The right side is a bit, but for a certified binary previous tail it is the **entire integer** E(n−1,j). This is why dropping the tail after one row is reversible when the next row needs more integer centers. It uses the actual named half-gaps, not a fresh random tape. This is the discrete counterpart of retaining the address and the survivor value in the [staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

Start with midpoint m=1 and fold it against each full even center 2E(n,j). Before processing row n, only keep the previous row's head through its certified cutoff K. In the new row proceed through at least K, reopening previous entries on demand past K by the parity formula. Once a computed position j≥K has E(n,j)≤1 and m=1, every later even entry is binary by induction against the previous binary tail; the midpoint remains 1 on all those centers. The actual apex follows from the previous apex 1 and the last even center 0 or 2; the midpoint then folds to zero against it, certifying both trial apices.

The new least safe positive cutoff is one plus the last computed depth with E(n,j)>1 or m≠1; the whole portion after the stopping point was proved safe. This permits shrinking on arbitrary rows. If there is no stop before or at the last even center, the exact last center decides: if it is not binary, the actual apex fails; otherwise m≠1, so the two trial apices cannot both equal 1. Consequently there are no false certificate failures from choosing too small a preset depth. This is an algorithm, not an estimate bounding the work on arbitrarily large primes.

## Replay

Run the following with 50,000,000. A full absolute-difference triangle independently agreed on the first failure (or absence of one) on 1,200 deterministic synthetic 50-gap tapes, including 197 failures. The fixed-depth fifty-million replay uses the same certificate as the ten-million note, with its first argument changed to fifty million.

~~~js
function adaptive(M){
const sieve=new Uint8Array((M+1)>>1);
for(let p=3;p*p<=M;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=M;q+=2*p)sieve[q>>1]=1;
const g=[0], E=[0]; let prev=3,K=0,n=0,max=0,record=0,folds=0,peakExcess=0,fromTail=0,lastPeak=0,first=[0,0],tails=0;
function bit(row,j){let z=0;const mask=j-1;for(let l=mask;;l=(l-1)&mask){z^=g[row-l];if(!l)return z;}}
for(let p=5;p<=M;p+=2)if(!sieve[p>>1]){
 let x=(p-prev)/2,m=1,bad=0,j=1;n++;prev=p;g[n]=x&1;
 for(;j<=n;j++){
  m=Math.abs(m-2*x);folds++;
  if(x>1||m!==1)bad=j;
  if(j>=K && bad<j){E[j]=x;break;}
  if(j===n)return {failure:[p,n,j,x,m,K]};
  const old=j<=K?E[j]:bit(n-1,j);
  if(j>K)fromTail++;
  E[j]=x;x=Math.abs(x-old);
 }
 K=bad+1;
 if(K!==j)tails++;
 if(K>max){max=K;record=p;first=[p,K];}
 if(j>peakExcess)peakExcess=j;
 if(K===max)lastPeak=p;
}
return {M,n,last:prev,max,record,lastPeak,folds,avg:folds/n,fromTail,peakExcess,lastK:K,tails};
}
console.log(adaptive(50000000));
~~~

The theoretical obligations are still open: in particular, the verifier by itself gives no Cramér-scale prime-gap bound, uniform parity or odd-divisibility run control, or uniform upper bound on the moving barrier.
