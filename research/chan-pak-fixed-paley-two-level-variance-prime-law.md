# Exactly when two weighted apex levels preserve variance on a prime Paley wing

For a Paley tournament of prime order p≡3 mod 4, the fair one-apex mean and variance can be matched by two positively weighted masks **iff p−2 is a square**. In that case one mask must be unanimous. Otherwise exactly three weighted masks suffice. If physical complements must be present with matching weights, the exact counts are four and six, respectively.

This refines [Nemenyi's weighted Paley(7) and Paley(27) variance examples](https://github.com/eliottcassidy2000/math/blob/31bfcf939d254c7d1a34fb57e0fc85582a5e8f69/05-knowledge/results/nemenyi_paley_fixed_apex_variance_exact_16_masks_20261212.md) and complements the [general six-mask result with physical pairs](https://github.com/eliottcassidy2000/math/blob/f65c2b196e1352cfae4614bd046599a574ac39ad/05-knowledge/results/heraclitus_apex_weighted_complement_variance_exact_six_20261212.md). This is a fixed-core observer, not a universal cross-core bank.

## The two-level condition

For an odd arc-transitive wing of order n, all the one-apex path-cover observables are affine functions of k(n−k), where k is the size of the mask; the Hamilton observable has nonzero slope. Equivalently preserve the first two moments of Z=(n−2k)². Under fair independent signs those moments are E Z=n and E Z²=3n²−2n. The possible values of Z are the positive odd squares up to n².

Two levels a²<b² work with positive weights exactly when

    a² < n < b²,       (n−a²)(b²−n)=2n(n−1).

Indeed mean n determines the two weights, and this is the resulting variance. A single level cannot work. Three levels always suffice: the fair first/second moment point lies in the convex hull of the (Z,Z²) points in the plane. For an arc-transitive wing the complement of each mask has the same Z, so taking both masks at each used level exactly doubles these support budgets. Positive weights are allowed throughout.

## Prime and prime-power consequences

If n=p is prime, n−a² is prime to p. Consequently p divides b², hence b=p. The equation then reduces to p−a²=2. Conversely if p−2 is an odd square that pair of levels works; the unanimous level has probability 2/(p²−p+2). The first prime orders are 3,11,83,227,443,1091. This recovers the 7 versus 27 contrast only on the prime side; 27 has genuinely different arithmetic.

Let n=p^r, with p≡3 mod4 and r odd. Suppose p divides a. Then because a²<n, v_p(n−a²)=2v_p(a)<r. The two-level equation gives

    v_p(b²−n)=r−2v_p(a)<r,

which is odd, and therefore also equals v_p(b²), a contradiction. Thus p∤a, and b is a multiple of p^((r+1)/2). Write b=p^((r+1)/2)c. The exact finite test becomes

    (p^r−a²)(pc²−1)=2(p^r−1),   1≤c≤p^((r−1)/2),   a,c odd, a²<p^r.

Modulo p this forces a²≡−2, so **every odd extension over a prime p≡7 mod8 still needs three levels** (or six masks when paired). This obstruction is to two weighted levels, independent of the different divisibility thresholds for equal-weight banks.

For p=3 there is an explicit opposite result: a=1,c=1 works at *every* odd r, with upper square 3n and weight (n−1)/(3n−1). At 27 the only possible pairs of signed sizes are **(1,9) and (5,27)**. The first does not use an all-in or all-out mask; over a prime order the arithmetic makes that impossible. Both pairs match the cross moments among all cover slots on the same fixed wing. This uses the square structure of the actual signed sizes, not a proposed transfer from Collatz.

## Standalone check

```js
function two(n){
 const R=[];
 for(let a=1;a*a<n;a+=2){
  const d=n-a*a,X=2*n*(n-1);
  if(X%d)continue;
  const b=Math.floor(Math.sqrt(n+X/d));
  if(b%2&&b<=n&&b*b===n+X/d)R.push([a,b]);
 }
 return R;
}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
const small=[3,7,11,19,23,27,31,43,47,83,227,343].map(n=>[n,two(n)]);
let checked=0, primeExamples=[],powers=[];
for(let p=3;p<=10000;p+=4)if(prime(p)){
 const a=Math.floor(Math.sqrt(p-2)),z=two(p);
 if(JSON.stringify(z)!==JSON.stringify(a*a===p-2?[[a,p]]:[]))throw Error("prime classification");
 if(z.length)primeExamples.push(p);checked++;
 for(let q=p**3;q<=10**6;q*=p*p){
  const exp=Math.round(Math.log(q)/Math.log(p));
  const pairs=two(q);
  if(pairs.some(([a,b])=>a%p===0||b%p**((exp+1)/2)!==0||
      (q-a*a)*(b*b/q-1)!==2*(q-1))||(p%8===7&&pairs.length))throw Error("power criterion");
  if(pairs.length)powers.push([q,pairs]);checked++;
 }
}
if(JSON.stringify(two(27))!=="[[1,9],[5,27]]"||two(7).length)throw Error("small");
console.log({checked,small,primeExamples,powers});

```
