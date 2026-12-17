# Quotient the Pell square by reflection without losing the linked exponent

This refines the [exact square period in the width-84 veto](https://github.com/eliottcassidy2000/math/blob/b8301fc0b1ea37c3fb5c36b5f25172a3adc6230e/research/collatz-84-square-shadow-exact-period-and-linked-bank-compression.md). It halves the distinct square evaluations at decisive prime 13121 (6,561 to 3,281) while retaining the exact set of admissible exponents. This is a verifier improvement, not a new inverse-length exclusion.

Let S=1+√6, V=(5+2√6)², d=ord(V) mod p, and write S(5+2√6)^e=x_e+y_e√6. Then the square read is affine in the rational coordinate of A V^e with A=S²=7+2√6. For p≥7, put R=Abar/A. Equality of two square reads allows the factorization
```
(V^e−V^f)(1−R V^(−e−f))=0.
```
For an inert prime this is in a field. At a split prime first project to one factor; V and R have norm one, so their projection is injective on the norm-one units, and A is invertible since its norm is 25. Consequently e=f mod d or V^(e+f)=R. If R is outside the subgroup, there is no collision. Otherwise write V^b=R; the complete fibers are singleton or paired orbits under e↦b−e. Compute b by finding the slot where A V^b=Abar, not by looking for a repeated initial scalar value: exponent zero might itself be a fixed point while other values collide. At p=5 a split factor has one surviving exponential, which is injective over its period of two.

For a linked exponent e≡r mod M put g=gcd(M,d). If g does not divide b−2r, the selected coset mod g cannot contain both members of any reflected pair and its d/g reads are distinct. Otherwise it is invariant; its distinct count is (d/g+F)/2, with F the number of t mod d/g solving 2t≡(b−2r)/g. Equivalently, evaluate the square predicate only once per fiber, but allow the fiber if **either** exponent label matches the linked coset. The [gluing atlas B07](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction between a fiber and its size is literal: replacing the pair by one arbitrary exponent could cause a false veto.

## Exact inventory

From 5 through 30,000 the exact-period bank has 16,278,814 slots but only 8,874,631 distinct prime-tagged readouts; 2,327 primes have collisions. At 23 the (period, distinct count, b) triple is (11,6,4); at 89 the period is five with no fold. At 13121 the reflection center is 1021. This is a full inventory, not a claimed wall-clock speedup.

```js
const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
let slots=2,reads=2,folds=0;const rows=[];
for(let p=7;p<=N;p++)if(P[p]){
  const seen=new Set();let x=7%p,y=2,d=0,b=null;
  do {
    if(x===7%p&&y===p-2)b=d;
    seen.add(x);
    const u=(49*x+120*y)%p;y=(20*x+49*y)%p;x=u;d++;
  }while(x!==7%p||y!==2);
  let fixed=0;
  if(b!==null)for(let j=0;j<d;j++)fixed+=2*j%d===b;
  if(seen.size!==(b===null?d:(d+fixed)/2))throw Error([p,b,d,seen.size]);
  slots+=d;reads+=seen.size;folds+=seen.size<d;
  if([23,89,163,13121].includes(p))rows.push([p,d,seen.size,b]);
}
if(slots!==16278814||reads!==8874631||folds!==2327||
   JSON.stringify(rows)!=="[[23,11,6,4],[89,5,5,null],[163,27,27,null],[13121,6561,3281,1021]]")throw Error("ledger");
```
