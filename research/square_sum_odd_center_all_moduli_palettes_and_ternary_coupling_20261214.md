# All-moduli obstruction for odd-center square-sum palettes

Call a set of root residues modulo an integer m a certified port palette if for every selected pair of residues, including equal residues, their squared sum minus 2C is not a square residue mod m. Such a certificate makes every physical port pair safe, but it is stronger than integer nonsquareness of a finite bank.

The [odd multiple-of-three construction](https://github.com/eliottcassidy2000/math/blob/cc4ae6c4adb03b5dc6043e2637edf95af2c6d520/research/square_sum_odd_multiple_three_five_sixths_ports_20261214.md) is sharp **over all finite moduli**, not just modulo 12. Moreover:

| Fixed odd center C | Maximum certified density over all moduli | Consequence for actual star height |
|---|---|---|
| C≡0 mod 3 | 5/6 | existing coefficient 36/25 |
| C≡1 mod 3 and C≡3 or 5 mod 8 | 3/4 | coefficient at most 16/9 |
| C≡2 mod 3 and C≡3 or 5 mod 8 | 7/9 | **coefficient at most 81/49**, with the stretched-exponential relative upper error |

For the last row, centers 5 and 11 give examples. No entry in the density column is claimed to bound integer port independence without the congruence-certificate restriction. The new actual height upper bound uses the [private-leaf reduction for nonsquare 2C](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md). Every odd C has nonsquare 2C.

## Other primes always have enough conflict partners

At an odd prime p≥5, call a pair a,b safe for lifting if a²+b²−2C is a nonzero square mod p, or is zero and both a and b are nonzero. The bipartite graph on two copies of F_p with these edges has a perfect matching, for every C. To see this for p≥29 it suffices to use only the nonzero squares. The minimum degree is at least (p−3)/2: the equation (b−z)(b+z)=2C−a² gives p−1 pairs when the right side is nonzero, at most two of them with z=0, and the nonzero-z pairs count twice over each distinct b. When the right side vanishes all nonzero b work.

If this symmetric graph has no bipartite perfect matching, Hall supplies a set A with |N(A)|<|A|. Then S=A∖N(A) is independent and N(S) is contained in N(A)∖A, so |N(S)|<|S|. But every independent S has size at most 2√p+2. Indeed the matrix K_(a,b)=χ(a²+b²−2C), with the quadratic character extended by 0, has operator norm at most 2√p. The character matrix χ(x+y−2C) has norm √p by the elementary quadratic-character correlation (its Gram matrix is pI−J), and pulling it back along squaring multiplies the norm by at most 2 because a square has at most two roots. The entries on S×S are negative except for at most 2|S| zeros. Applying the operator norm to the indicator of S gives the bound. For p≥29 this is less than the minimum degree, contradicting the Hall defect. The remaining seven primes 5, 7, 11, 13, 17, 19 and 23 are covered by the exact finite matching replay below.

Any such matched pair lifts to a bijection between its p-adic residue fibers modulo p^k. A nonzero square lifts for every choice of the two roots in their fibers, so any bijection works. When the value is zero and both residues are units, hold a and solve b²=2C−a² in the designated b class by Hensel. The inverse comes from the designated a class, again by Hensel. Thus every p≥5 supplies a permutation of the roots mod p^k, with each paired sum a square mod p^k.

At the prime 2, for odd roots and k≥3, the square residues are exactly 1 mod 8 and their fibers all have size four. If C≡1 mod 4 take z=0, otherwise take z=2; the permutation of square values x↦2C+z²−x stays in the class 1 mod 8 and lifts between the equal-size root fibers. Hence on *odd roots* the dyadic chart also supplies a square-sum permutation.

## The full deficit is read at 3

It suffices to take the certificate modulus divisible by 8 and 9, refining any modulus without changing the palette density. For each case build an injection on a part of the ternary roots into the same part, whose CRT product with the other prime permutations gives a square-sum permutation on the corresponding part of all odd roots. A certified set and its permutation image are disjoint there. Therefore it retains at most half of the part with a permutation, even if that permutation has fixed points; outside it we charge everything. Adding all even roots gives an upper bound for total density.

- If C≡0 mod 3, pair the roots divisible by 3 with a single nonzero class bijectively, and reverse the pairing on that class. Any such cross sum is a nonzero square mod 3 and hence a square at every precision. The covered part has size 2/3. Thus at most 2/3 of all odd roots can be kept, giving total density 5/6. The known palette reaches it.
- If C≡1 mod 3, the graph mod 3 has a safe matching: 0↦0 gives a nonzero square, and the two unit residues can each be matched to themselves via the zero-unit lift used above. The covered part is the entire odd chart. Thus the total upper density is 3/4. When C≡3 or 5 mod 8, retain all even roots and the odd roots whose squares are 1 mod 16. Two odd roots in this class have port sum 12 or 8 mod 16, respectively, so the density 3/4 is attained.
- If C≡2 mod 3, let A be roots divisible by 3, and B the two unit classes satisfying b²≡2C mod 9. Their proportions are 1/3 and 2/9. Match *all* B into a subset of A: for b in either class set D=(b²−2C)/9 modulo 3^(k−2). As b ranges over the class, D ranges bijectively (its derivative in the class coordinate is 2b, a unit). Take u≡(D−1)/2 mod 3^(k−2), and distinguish the two b classes by giving u different top digits modulo 3^(k−1). Then a=3u is distinct for all b, and a²+b²−2C is a square mod 3^k because D+u²≡((D+1)/2)² mod 3^(k−2). Reverse these pairings and fix every other unit root, whose self-pair is a nonzero square mod 3. The covered part is of size 8/9, so at most 5/9 of odd roots can be kept. For the matching construction retain all even roots, all odd roots in A, and the odd roots outside A∪B whose squares are 1 mod 16. In the listed classes C≡3 or 5 mod 8 the last group is internally safe by the dyadic test. Its cross pairs with A are nonsquares mod 9 by the definition of B, and A is internally safe mod 3. CRT counts the odd-root fraction as 1/3+(4/9)/2=5/9. Thus the density 7/9 is attained in those classes.

For all these constructions even–even and even–odd pairs are already nonsquare mod 4 (values 2 and 3) because C is odd. For the new 7/9 construction, the private-leaf transfer drops only O_C(M exp(−c(log M·log log M)^(1/3))) ports, so the leading upper coefficient is (9/7)² and the relative error has the same stretched-exponential shape.

## Exact small-prime replay

```js
let cases=0;
for(const p of [5,7,11,13,17,19,23])for(let C=0;C<p;C++){
 const Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 const m=x=>(x%p+p)%p;
 const V=Array.from({length:p},(_,i)=>i);
 const E=V.map(a=>V.filter(b=>{const n=m(a*a+b*b-2*C);return Q.has(n)||(n===0&&a!==0&&b!==0);}));
 const to=Array(p).fill(-1);
 function aug(a,seen){for(const b of E[a])if(!seen.has(b)){
   seen.add(b);if(to[b]<0||aug(to[b],seen)){to[b]=a;return true;}
 }return false;}
 for(const a of V)if(!aug(a,new Set()))throw Error([p,C,a]);
 if(new Set(to).size!==p)throw Error("not a permutation");
 cases++;
}
if(cases!==95)throw Error(cases);
```
