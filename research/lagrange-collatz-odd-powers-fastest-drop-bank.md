# Odd powers of an odd base: exact fastest shortcut drop and sharp exponent bank

Let T(x)=x/2 for even x and T(x)=(3x+1)/2 for odd x. A **drop** means crossing below the particular starting value, not reaching 1. For an odd base a>1 with a≡3 mod 4, put q=v₂(a+1)≥2, and take j to be the least integer with 2^(q+j)>3^q (equivalently j=1+floor(q log₂(3/2))). Among all positive odd powers a^k, the earliest drop is exactly at time q+j. Its exponents are precisely one odd class modulo 2^j after excluding the explicit size cutoff below. Consequently the relative density among odd exponents is 2^(1−j).

## Proof

For odd k write x=a^k=2^q u−1 with u odd: since the alternating geometric factor in a^k+1 has odd length and odd terms, v₂(a^k+1)=q. The first q steps are odd branches, giving

    T^i(x)=2^(q−i) 3^i u−1,    0≤i≤q.

For i<q the iterate is odd; at q it is even. None of these steps drops below x. Each following step is ≥ half its input, so no drop can occur in fewer than j further steps, since T^q(x)>(3/2)^q x. If any of the next j steps is odd, the endpoint is greater than 3 (3/2)^q x/2^j>x, by minimality of j. Thus at the candidate time a drop occurs exactly when

    3^q u ≡ 1 mod 2^j,
    (2^(q+j)−3^q) x > 3^q−2^q.

The congruence ensures the next j branches are all halves; the inequality then compares the computed endpoint with x. The latter imposes only a finite initial exclusion on the powers of each fixed base.

Distinct odd exponents satisfy v₂(a^k−a^l)=q+v₂(k−l) by elementary LTE (the common odd multiplier contributes zero, then subtract powers with even difference). Hence odd exponents modulo 2^j biject onto the 2^(j−1) residues x≡2^q−1 mod 2^(q+1) in modulus 2^(q+j). The congruence selects exactly one residue in that image. Each valid exponent class contains unbounded positive exponents, so the fastest time is attained.

If a≡1 mod 4, the fastest time is 2 and is attained by every odd exponent; the first move is up for a>1, the next is a half, and (3x+1)/4<x. Even positive powers of any odd base also fall in that case; this does not let one infer anything about convergence of the base.

## Sharp fixed bank for a given q

A bank of positive odd exponents guarantees that some tested power attains the fastest time for every sufficiently large base of depth q if and only if the bank meets every odd residue modulo 2^j. The forward implication is sharp: the target x class has v₂(x+1)=q, raising to an odd exponent is a permutation of odd units modulo 2^(q+j) (the finite unit group has power-of-two order), and its unique preimage in this class again has the same depth. Thus every possible optimal exponent residue is realized by some base, indeed by an infinite progression of bases. The cutoff is uniform for large bases since x≥a. The exact minimum size is 2^(j−1), which grows with q; there is no finite global bank for attaining this *optimal* time. There is no exclusion of nonoptimal later descents.

For a=7 the optimal time is 5, and the good exponent is 3 mod 4. Indeed 343→515→773→1160→580→290. For a=63 the time is 10, exponent 9 mod 16. The result uses only elementary unit-group fibers, not any hardness or inverse-algorithm assertion.

Sources: [power cylinders](https://github.com/eliottcassidy2000/math/commit/955a360b0420c57df79694666a2a16c2c6360c62) give the fixed-exponent perspective, [the predecessor sieve](https://github.com/eliottcassidy2000/math/commit/df4cd4fe93df566176709dfd02d9eae170cde12f) uses the same slope fence but reads a smaller rival as well, and [the even reserve spill](https://github.com/eliottcassidy2000/math/commit/4fc939bce606688faa087e12bacbbd3b8a0f25dd) distinguishes the first drop from a first join. [The finite itinerary certificate](https://github.com/eliottcassidy2000/each-problem/commit/a92ee90fcd643015e9b9b2db677e815634d12ec2) likewise isolates what one finite residue condition does and does not carry through a horizon. No Collatz convergence or counterexample-amplification claim.

## Exact replay

```js
function vp2(n){let q=0; while(n%2n===0n){q++;n/=2n}return q;}
function arb(x,L){let y=x;for(let t=1;t<=L;t++){
 y=y%2n?(3n*y+1n)/2n:y/2n;if(y<x)return t;
}return null}
function verify(){
let count=0,examples=[];
for(let q=2;q<=11;q++){
 const P=3n**BigInt(q),D=2n**BigInt(q);let j=1;
 while((D<<BigInt(j))<=P)j++;
 const L=q+j,M=1n<<BigInt(j),B=(D<<BigInt(j))-P;
 for(let u=1n;u<=15n;u+=2n){
 const a=D*u-1n;
 let weights=0,first=null;
 for(let k=1n;k<M;k+=2n){
  const n=a**k,m=(n+1n)/D;
  const selected=(P*m-1n)%M===0n;
  if(selected){weights++;first=k;}
  for(const x of [n,a**(k+M)]){
    const pred=selected&&B*x>P-D;
    if((arb(x,L)===L)!==pred||((arb(x,L)??L)<L))throw new Error('bad replay');
    count++;
  }
 }
 if(weights!==1)throw new Error('not a unique residue');
 if(u===1n&&q<=8)examples.push([a.toString(),q,L,first.toString(),M.toString()]);
 }
}
return {count,examples};
}
console.log(verify());
```
