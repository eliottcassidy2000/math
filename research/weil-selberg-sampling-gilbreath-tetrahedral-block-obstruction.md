# The integer read in Selberg sampling, and a tetrahedral obstruction for Gilbreath averages

Bodi Shaibat's [Real degrees in the Selberg class, v1](https://hexagonmath.org/2612.03803v1) proposes an entire Selberg-class construction at every real degree d>60/13. Sections 2–5 use a Gaussian involution in real dimension, a derivative estimate relating d to d+2, short-interval prime samples, and Neumann inversion in a norm with *separate exact integer coordinates*, notably at 1. The proof takes cells of length X^(1−rho), needs rho<13/30 for the stated short-interval prime input and d rho>2 for summing the reconstruction error. The inverse must be bounded in aggregate and small on the unit evaluation. This is a description of the proposed proof, not an independent verification of the Selberg-class claim.

We test the transfer that retains only exact block averages in the linear parity model for Gilbreath. The result is an exact obstruction, not a statement about the distribution of actual prime gaps.

## Two seam conditions are complete; three are not

Let m≥2 be a power of two and start with adjacent binary blocks of length m, each with precisely m/2 ones. Write D=I+S over F_2 for the parity shadow of absolute differences. By characteristic-two binomial expansion, D^m=I+S^m, so at that depth the block between consecutive input blocks is exactly their XOR. Call this XOR a seam output.

1. With just two input blocks, every even seam output w is possible. If k=|w|, exactly binom(k,k/2) binom(m−k,(m−k)/2) ordered pairs of half-full blocks have XOR w. On the flipped positions each input must use exactly k/2 ones, and on the unflipped positions there must be (m−k)/2. Odd w cannot occur. Thus retaining both block means leaves precisely 2^(m−1) possible seam outputs; m−1 additional binary readings are necessary in the worst case and sufficient by reading all but the last output bit.
2. With three input blocks, **any pair** of even seam outputs w1,w2 is jointly attainable. Take the first block's signs in {−1,+1} and record the four position classes given by the pair of mask bits (w1,w1 XOR w2). The first block and the two reconstructed blocks have mean zero exactly when the three signed sums with characters 1, (-1)^w1, (-1)^(w1 XOR w2) vanish. Since m and both masks are even, all four class sizes have the same parity. If they are even, give each class imbalance zero. If odd, give the classes imbalances +1,−1,−1,+1 in order 00,01,10,11. These are feasible and annihilate all three characters.
3. With four input blocks there are three prescribed even seams which are jointly impossible, already at m=4. Give the cumulative masks (w1,w1 XOR w2,w1 XOR w2 XOR w3) across positions the column profiles 000,011,101,110, once each; for any larger dyadic m, add m−4 copies of 000. All three masks and hence all three seams are even. For four half-full blocks the within-profile imbalances must annihilate the constant character and the three sign characters. Restricted to these four profiles the character matrix is the invertible four-by-four Hadamard matrix. It forces every imbalance to be zero, impossible because every class has odd size. Any two of the desired seams, even at nonconsecutive boundaries, can be realized by assigning separate pairs or using the preceding three-block argument.

For m=4, the direct replay finds 464 of the 512 triples of even seam masks attainable. The missing ones cannot be identified from either single-seam admissibility or two-seam admissibility. In particular an averaging observer cannot support an arbitrarily accurate reconstruction of the depth-m parity block: the same recorded averages permit the all-zero and all-one seam for every dyadic m≥2. No short-interval prime count turns this synthetic collision into a claim about actual primes.

```js

const wt=x=>{let n=0;while(x){x&=x-1;n++}return n};
function replay(m){
 const B=Array.from({length:1<<m},(_,i)=>i).filter(i=>wt(i)===m/2);
 const P=new Set,Q=new Set;
 for(const a of B)for(const b of B)for(const c of B){
  P.add((a^b)|((b^c)<<m));
  if(m===4)for(const d of B)Q.add((a^b)|((b^c)<<m)|((c^d)<<(2*m)));
 }
 if(P.size!==2**(2*m-2))throw Error("pair");
 if(m===4&&(Q.has(12|(6<<4)|(12<<8))||Q.size!==464))throw Error("triple "+Q.size);
 return [m,P.size,Q.size];
}

console.log(replay(4),replay(8));
```

## Cross-checks in the archive

* The [Gilbreath–Lucas parity archive](https://github.com/eliottcassidy2000/math/blob/e534d3e271e80e9cecd05ce7a20e43933f183e6e/05-knowledge/results/hadamard_fibonacci_gilbreath_lucas_fibers_20261212.md) uses literal parity dynamics, but its Fibonacci input constraint is not fixed Hamming weight. Here the power-of-two depth is what makes entire equal-mean seams compete.
* The [Pollock sign-cube parity tetrahedra](https://github.com/eliottcassidy2000/math/blob/83c59eb7ed64d8815319c1c3552d8b265346c001/research/pollock-sign-cube-balanced-tetrahedra-census.md) use exactly the four profiles above, with three distinct pairings. In the present problem their three characters and the constant character span the imbalance space; the very same tetrahedron that witnesses balance of its three coordinate signs prevents a signed coloring that preserves **all four** raw block means.
* The [balanced-cut joint lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md) likewise distinguishes individual lifts from one common lift. Here the missing object is one coloring of shared positions, not a globally fixed section. The correspondence is about observer loss, not a construction of arithmetic Frobenius.

Next target for the prime work: find a bound on exact marked iterated-gap coordinates that supplements prime-density or low-moment estimates. Merely replacing each block by its average is ruled out even for this simplest dyadic shadow.
