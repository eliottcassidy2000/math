# Fixing the gap ratio changes the sharp logarithmic constant

In the [unrestricted two-gap wheel](https://github.com/eliottcassidy2000/each-problem/commit/701d2e5e4aabc879a239d38e3ed66233a58abfbb), the longest admissible train under full-gap cap G has (2+o(1)) log G sites. Now fix coprime positive r,s with H=r+s≡0 mod 3, and require the two half-gaps to be a=rg,b=sg with 3∤g. Let M_rs(G) be the largest admissible site count for such a fixed ratio. Then, for fixed r,s,
```
M_rs(G) = (2/C_H + o(1)) log G,
C_H = (1/φ(H)) Σ_{1≤l<H, gcd(l,H)=1} H / max(l,H−l).
```
The same leading upper bound holds for actual consecutive primes uniformly in starting height. The matching lower bound for actual consecutive primes remains conditional on Dickson, including the composite guards. Examples: ratios 1:2 and 1:5 have constants 4/3 and 5/3; the leading constant depends only on the denominator a+b after the common factor is stripped, not on the individual coprime split. In the mod-3 class here, H≥3 and C_H>1, so every fixed ratio has a strict loss from the freely chosen ratio.

## Exact divisibility criterion

For 2m sites the offsets are 2gHk and 2g(Hk+r), 0≤k<m. Ignore the prime 2 since all offsets are even. For an odd prime q dividing g, the offsets all coincide. If q divides H but not g they occupy at most two residues, also harmless. For q∤gH multiply by (2gH)^−1 modulo q. The two tracks become the cyclic intervals [0,m−1] and [c,c+m−1] where c=rH^−1 mod q, 0≤c<q. The union fills the circle iff **m≥max(c,q−c)**. This follows because the two forward gaps between the initial sites are c and q−c (for coincident initial sites there is just the gap q).

Let B_m denote the product of all odd primes q∤H satisfying that criterion. Then the whole train is admissible **if and only if B_m divides g**. There are no more conditions: primes q>2m cannot be filled, and 3∤B_m follows from 3|H. In particular the least allowed multiplier is exactly B_m, with full-gap cap 2 max(r,s) B_m. Reversing the two gaps negates c modulo q and leaves the test unchanged. A train of odd length is between two even cases differing by just one site.

## Asymptotic and actual primes

For all q>r with q∤H there is a unique l in the unit classes mod H such that c=(r+lq)/H. It is determined by l≡−r q^−1 mod H. The phase map is a bijection between prime residue classes and the admissible l values. In class l the test includes exactly those q at most mH/max(l,H−l)+O_(r,s)(1). The fixed-modulus prime number theorem in arithmetic progressions, in the form that the sum of log q in one unit class up to X is asymptotic to X/φ(H), gives log B_m ∼ C_H m. This yields both bounds for admissible patterns by inverting the exact least multiplier.

For actual primes, first apply the [uniform two-track upper bound from the unrestricted ratio](https://github.com/eliottcassidy2000/each-problem/commit/701d2e5e4aabc879a239d38e3ed66233a58abfbb) at the *actual* gap cap 2 max(r,s) g. It gives m=O_(r,s)(log(2g)). After discarding the first two sites, the first remaining value is greater than 2Hg, hence exceeds 2m once g is large. The suffix of 2(m−1) sites cannot hit any of the wheel primes q≤2(m−1); otherwise the divisible value would be strictly larger than q. Thus B_(m−1) divides g for the suffix, giving the same leading upper bound with no starting-height restriction. Bounded g contributes only bounded length. To realize the admissible templates conditionally, use the same fixed-span independent composite guards and [Dickson's linear-forms conjecture](https://arxiv.org/abs/1311.7003) as in the unrestricted proof.

## Replay and small examples

The cyclic-interval test agrees with direct covers on the following small bank. Ratio 1:2 starts with B_3=5 and B_6=35; ratio 1:5 has B_3=1 and B_6=35. This is a modular existence assertion, not a least actual prime start.
```js
const mod=(x,p)=>(x%p+p)%p;
const isP=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d);
for(const [r,s] of [[1,2],[1,5],[2,7],[1,8],[5,7]]){
 for(let m=2;m<=14;m++){
  const H=r+s;
  for(let q=3;q<=2*m;q++)if(isP(q)){
   const seen=new Set();
   for(let j=0;j<m;j++){seen.add(mod(j*H,q));seen.add(mod(j*H+r,q));}
   if(H%q===0){if(seen.size===q)throw Error("small residue collision");continue;}
   let c=0;while(mod(c*H-r,q))c++;
   if((seen.size===q)!==(m>=Math.max(c,q-c)))throw Error("wrong circle gap");
  }
 }
}
```

The mechanism is complementary to the [depth-two residue-permutation wheel](https://github.com/eliottcassidy2000/math/commit/ebed27b016fd2368996357d2d980c987143a5ebe): a solved period supplies actual affine tracks; forcing that period from a finite alphabet is an additional hypothesis. This result does not imply anything about the unrestricted prime-2 Gilbreath wall.
