# Four widely separated first jets with one named cleanup swap

For quartic moment repair, place first-jet centers at **0, D, 2D+1, 3D+4** (successive gaps D, D+1, D+3). Divide the first difference by W−1; the four Newton columns are E(x)=(1,x,binom(x,2),binom(x,3)). Write Δ for their absolute determinant, the product of the six pairwise differences divided by 12. The exact Smith factors are
```
(1, 1, q, Δ/q),   q = 2^[4|D] · 5^[D≡2 mod 5].
```
In particular the quotient is cyclic unless D≡0 mod 4 or D≡2 mod 5. This extends the [three-center cubic defect](https://github.com/eliottcassidy2000/math/blob/2504f1527447ae4c9730e158e071c074077090ff/research/gilbreath-three-slab-cubic-newton-smith-cleanup.md) in the [Newton-lattice register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md).

Better still, the **same named swap from slot 2 to slot 3 in the first slab** supplies a generator for a positive-density family of D. Its quotient column is E(2). The original columns plus E(2) generate the full integer lattice iff
```
D is odd; D mod 5 lies in {0,1,4}; D mod 7 ≠ 4; D mod 11 ≠ 6.
```
For example all D≡1 mod 1540 work. This locates an abstract generator at physical slots independent of D. It does not provide arbitrary disjoint repetitions of the generator or ensure the required orientation on an already rounded board.

## Exact invariant factors

The first factor is one, and the gcd of the two-minors is one because the first two rows and columns (0,D) and (0,2D+1) give D and 2D+1. For primes p≥5 the Newton matrix is row-equivalent to the degree-three Vandermonde matrix modulo p, so its rank is the number of distinct centers mod p. To fall to rank two, either a triple coincides or two disjoint pairs coincide. Taking gcds of the relevant affine differences shows that among p≥5 only p=5 is possible, at D≡2 mod 5, where 0,2D+1,3D+4 coincide. Since 3(2D+1)−2(3D+4)=−5, at least one of those two nonzero centers has valuation exactly one; use it, 0, and D in the Vandermonde three-minor on the first three rows. This proves that 5 occurs just once in the gcd of the three-minors.

At 2 the Newton columns depend only on the residue mod 4, and the four residue columns form a basis. There are fewer than three distinct residues exactly at D≡0 mod 4. The difference (3D+4)−D=2D+4 has valuation exactly two there, and each of these two centers differs by an odd number from 2D+1. Their first-three-row minor has valuation one after dividing by 2. Thus 2 also occurs just once.

At 3, the bottom coordinate is floor(x/3) mod 3 and the first three coordinates depend only on x mod 3. For D≡2 mod 3 there are three distinct classes already. For D≡0 mod 3 the two repeated pairs have differences D and D+3; for D≡1 mod 3 they have differences 2D+1 and 2D+4. In each case the two differences cannot both vanish mod 9, so the fourth row keeps a third independent direction. This establishes q and the final factor follows from the determinant.

## Why a named swap can suffice

For p≥5 the five columns generate modulo p iff they have four distinct center residues. A failure requires both a collision between two old centers and collision of E(2) with one of the residue classes that survive. The six possible old collision values for D over the rationals are 0, −1/2, −4/3, −1, −2, −3. Their sets of surviving center values are respectively {0,1,4}, {0,−1/2,5/2}, {0,−4/3,−5/3}, {0,−1,1}, {0,−2,−3}, {0,−3,−5}. Comparing to 2 shows that only 5, 7, 11 can obstruct among p≥5. The resulting good residues are exactly the ones displayed above.

Modulo 2 the residues of the five centers mod 4 cover all four classes iff D is odd. Modulo 3, if D≡0 or 1 the original two low classes are 0 and 1, so 2 adds the third, while the existing repeated class gives the independent fourth-coordinate direction by the preceding mod-9 check. If D≡2 mod 3, the repeated class has difference D+1 between D and 2D+1. This is nonzero mod 9 unless D≡8 mod 9; in that remaining case E(2) repeats the low class of E(D) but its higher digit differs. Thus 3 never obstructs. A full row rank modulo every prime means gcd of full minors one, hence full integer generation.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const choose=(n,k)=>{let c=1n;for(let i=1;i<=k;i++)c=c*(n+1n-BigInt(i))/BigInt(i);return c;};
function det(A){if(!A.length)return 1n;return A[0].reduce((v,a,i)=>v+(i%2?-1n:1n)*a*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);}
function sub(n,k){if(k===0)return [[]];if(n<k)return [];return [...sub(n-1,k),...sub(n-1,k-1).map(a=>[...a,n-1])];}
function dg(X,k){const M=Array.from({length:4},(_,i)=>X.map(n=>choose(n,i)));let g=0n;for(const I of sub(4,k))for(const J of sub(X.length,k))g=gcd(g,det(I.map(i=>J.map(j=>M[i][j]))));return g;}
for(let D=4n;D<=2048n;D++){
 const X=[0n,D,2n*D+1n,3n*D+4n];
 const q=(D%4n===0n?2n:1n)*(D%5n===2n?5n:1n);
 const delta=D*(2n*D+1n)*(3n*D+4n)*(D+1n)*(2n*D+4n)*(D+3n)/12n;
 if(dg(X,2)!==1n||dg(X,3)!==q||dg(X,4)!==delta)throw Error("Smith "+D);
 const gen=D%2n===1n&&[0n,1n,4n].includes(D%5n)&&D%7n!==4n&&D%11n!==6n;
 if((dg([...X,2n],4)===1n)!==gen)throw Error("cleanup "+D);
}
console.log("verified",2045);
```
