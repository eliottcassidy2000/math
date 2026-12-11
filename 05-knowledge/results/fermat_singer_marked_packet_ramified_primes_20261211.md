# The fixed three-character packet has one ramified sandpile digit

December 11, 2026. The [Fermat/Mersenne order-three channels](https://github.com/eliottcassidy2000/math/commit/a18f5ad5be7611adb35bb93b9af01d2fcc7a16c9) split into two equal cyclic factors away from the graph order. At the prime 3 that diagonal decomposition is not integral. Keeping the constant character with the two marked characters gives an exact replacement: their common integral packet has **one factor of 3**, not two.

Let m=2n, Q=4^n, s=(−2)^n, N=Q²+Q+1=s⁴+s²+1. On each of the two characters of order three the adjacency and Laplacian scalars are respectively
     
    a=1−2s,   L=2s²+2s−1.
     
On the constant character they are 2Q and 0.

## The 3-integral constant-plus-marked packet

Writing Q=1+3u gives N=3+9u+9u², so 3 divides N exactly once. Average over the subgroup of order N/3 in the cyclic norm group. This is an actual integral idempotent over Z₃ (its denominator is a 3-adic unit). Its image has a basis of the three coset-sums and identifies with the regular module of C₃. It retains all three characters of order dividing three, including the constant character. Let J be the three-by-three all-ones matrix in that basis. The induced Laplacian is
     
    (L/3)(3I−J).
     
It has the required eigenvalue 0 on constants and L on the two marked channels, which proves this identity over Q₃ and then on the integral lattice. Now s≡1 mod 3, and writing s=1+3u gives L=3+18u+18u², so L/3 is a 3-adic unit. The integer matrix 3I−J has Smith list (1,3,0), by its unit entries, two-minor gcd 3, and zero row sums. The single free factor is the graph's constant direction; the critical group has **Z/3 as a direct summand from this packet**. The remaining 3-primary summands, if any, lie outside it. Adjacency on the same packet is a unit, since a≡2Q≡−1 mod 3.

This is an integral common-frame effect: splitting characters first and copying their 3-valuations would predict two copies of Z/3. The constant and two marked characters have to be kept together at the ramified prime.

## Exactly when the other ramified cases occur

The ambient order and the two marked scalars satisfy
     
    gcd(N,a) = 7  if n≡2 mod 6, and 1 otherwise;
    gcd(N,L) = 39 if n≡2 mod 12, and 3 otherwise.
     
In particular these describe exactly when the simple nonramified packet splitting can fail at a prime dividing its scalar. They do not give the ramified 7- or 13-integral Smith list.

For adjacency any common odd divisor divides 21, since 2s≡1 implies 16N≡1+4+16. The prime 3 is excluded by a≡−1 mod 3. Modulo 7, a=0 iff s=4, and the order-six cycle of −2 gives n≡2 mod 6. At that residue N also vanishes, since s²=2 modulo 7.

For the Laplacian, reduce modulo L to get 4N≡9−12s. On the prime-to-3 part of the common divisor this forces s=3/4, at which L=13/8, so this entire part divides 13. Modulo 13, −2 has order twelve and s=3/4=4 occurs precisely at n≡2 mod 12; at that residue s²=3 and N vanishes. At 3 the first calculation fixes the common valuation at one.

Finally the two marked scalars themselves are coprime for each n: substitute 2s=1 into 2L=(2s)²+2(2s)−2 to get 1 modulo any common divisor. Thus no odd prime can appear in both of these marked adjacency and critical-group packets at the same stage, even though other character sectors may share primes.

This distinguishes the literal Fermat/Mersenne character data from the integral gluing of the marked packet. It does not assume that later Fermat numbers are prime or identify the finite norm graph with an absolute shtuka.

## Replay
The gcd and Smith tests replay at the first 300 even palettes using exact integers.

```js
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
for(let n=1;n<=300;n++){
 const s=(-2n)**BigInt(n),N=s**4n+s*s+1n,a=1n-2n*s,L=2n*s*s+2n*s-1n;
 if(gcd(N,a)!==(n%6===2?7n:1n))throw Error(["A",n]);
 if(gcd(N,L)!==(n%12===2?39n:3n)||L%9n!==3n)throw Error(["L",n]);
}
const M=[[2n,-1n,-1n],[-1n,2n,-1n],[-1n,-1n,2n]], minors=[];
for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(let c=0;c<3;c++)for(let d=c+1;d<3;d++)minors.push(M[a][c]*M[b][d]-M[a][d]*M[b][c]);
if(minors.reduce(gcd,0n)!==3n)throw Error("minors");
```
