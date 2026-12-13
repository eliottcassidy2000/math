# Exact prime collar for A203069 double misses

Let B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}. The consecutive unread primes in A203069 are exactly
- the prefix exception (53,59), and
- the pairs (p+6,p+12) with p≡47 mod 210, p>47, all p+B prime, and **both p−36 and p−34 composite**.

The second pair remains (1,116,452,663,1,116,452,669). The point here is that there is **no sieve remainder** in the count of these pairs. No infinitude of such tuples is implied.

[Gauss's double-miss certificate](https://github.com/eliottcassidy2000/math/tree/ace9c00f3bf1a547878c930ae00ec1b4d670e61f/research/a203069_double_blind_prime_constellation_20261213) forced the center class and the eleven primes. [Erdős's edge-labeled suffix certificate](https://github.com/eliottcassidy2000/math/blob/a0b454fab3efedced31ea37e7e0900d20934aade/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md) showed both composites suffice globally, and that p−34 prime precludes a double miss globally. It left p−36 as an obstruction in the small-contamination expansion. The extended suffix below shows it is a global obstruction **on actual prime feeds**, though not on every abstract 3,5,7-wheel feed.

## The missing obstruction at p−36

Run the same certificate from offset −70, starting at every reachable state at the appropriate phase. Constrain the B interval to its exact wheel word; the earliest possible positive center after 47 is 257, so all labels here are past the exact seed and the modulus-13 exceptional prime. In the prefix outside B the wheel-eligible variables, in order, are
```
-70,-66,-64,-60,-58,-48,-46,-36,-34.
```
A 1 encodes a prime, whether queried or not. In the reachable overapproximation, if both targets are missed and p−36 is prime, the only accepted collar masks are 254 and 255. In both they force primes at the seven offsets
```
-66,-64,-60,-58,-48,-46,-36.
```
Those offsets together with B cover every residue mod 13. One witness for residues 0,1,…,12 is
```
0,-64,-24,-10,-48,-60,6,-6,-18,-30,-16,-28,12.
```
Thus for any p>47 in the permitted class, at least one of the purported primes is a multiple of 13 strictly greater than 13. Both accepted abstract histories are impossible for the actual primes. The same replay excludes p−34 in all reachable histories. Sufficiency is the original −38 certificate. The small case p=47 is directly replayed, and its collar sites are 11 and 13, so it is indeed exceptional.

Writing N(A;X) for the number of positive p≤X with all p+A prime, and D(X) for the number of double-miss centers p≤X, we get the exact identity
```
D(X)= 1[X≥47] + N(B;X)
      − N(B∪{-36};X) − N(B∪{-34};X)
      + N(B∪{-36,-34};X).
```
No extra residue filter is needed in N: the offsets force p≡47 mod 210 whenever all eleven terms are prime. For 2, a positive p≥32 must be odd since the tuple contains several distinct terms >2. For 3, 5 and 7, the forbidden residues from B leave only p≡47; the earliest viable p is at least 32 because of offset −30, and direct trial division in 32≤p<47 excludes any case where a term equals its sieve prime. The included replay checks these reductions. The p=47 contribution of the four tuple counts cancels, because both additional sites are prime; it is restored by the leading indicator.

## Replay

Take Replay A in [Erdős's file](https://github.com/eliottcassidy2000/math/blob/a0b454fab3efedced31ea37e7e0900d20934aade/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md) up to but not including `const a=test(-38)`; it builds the labeled reachable graph and defines `test`. Then run:

```js

const t=test(-70);
if(t.vars.join()!=="-70,-66,-64,-60,-58,-48,-46,-36,-34")throw Error("collar variables");
const idx34=t.vars.indexOf(-34),idx36=t.vars.indexOf(-36);
if(t.yes.some(m=>((m>>idx34)&1)!==0))throw Error("-34");
const R=t.yes.filter(m=>((m>>idx36)&1)!==0);
if(R.join()!=="254,255")throw Error("-36 "+R);
const always=t.vars.filter((_,i)=>R.every(m=>(m>>i)&1));
const rep=Array.from({length:13},(_,r)=>[...localB,...always].find(x=>(x%13+13)%13===r));
if(rep.includes(undefined))throw Error("mod 13");
if(test(-38).out[0]!=="3")throw Error("sufficiency");
console.log({possibleCollars:R,forced:always,residueWitnesses:rep,first:witnesses(40).missedPrimes});

const mod0=(x,p)=>(x%p+p)%p;
for(const p of [3,5,7]){
 const rem=Array.from({length:p},(_,j)=>j).filter(r=>localB.every(a=>mod0(r+a,p)!==0));
 if(rem.join()!==String(47%p))throw Error("forced residue "+p);
}
const isP=x=>x>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,j)=>j+2).every(j=>x%j);
for(let p=32;p<=47;p++)if(localB.every(a=>isP(p+a))!==(p===47))throw Error("finite prefix");
```

The important distinction is between a long abstract-wheel exception and an actual-prime exception. The walk alone leaves two possible collars; the next arithmetic modulus eliminates both without an asymptotic estimate.
