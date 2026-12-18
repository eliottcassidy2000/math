# Thick-circle Smith losses for unequal probe distances

The [normal-probe staircase](https://github.com/eliottcassidy2000/math/blob/1ae3b8ff21d0883a0c5d15af1b39942b51a3d67d/research/witt-thick-circle-full-smith-via-normal-probe-staircase.md) assumes one common valuation for all differences within a vertical packet. That assumption can be removed entirely. Keep its distinct horizontal reductions, each packet's common reduction on y=x, and the exact staircase counts a+b−2j+1 at order j. The full Smith exponent multiset is the union, over packets, of the following greedy difference costs.

Order the vertical coordinates z_0,…,z_(m−1) of one packet by picking z_j among unused coordinates to minimize

    ν_j = sum_(h<j) v(z_j−z_h).

Take the first coordinate arbitrarily. Arbitrary ties are allowed. The packet contributes ν_0,…,ν_(m−1) to the global profile; ν_0=0. In particular only the tree of pairwise valuations is needed. Nothing assumes an exact probe on the circle.

## Normalization proof

In one packet use the monic Newton basis N_j(Y)=product_(h<j)(Y−z_h), j<m. Write d_j=N_j(z_j). The value matrix at the chosen nodes, on this basis, factors L diag(d_j): entries above the diagonal are zero, and every entry below it is divisible by d_j by the greedy rule. L is lower triangular with diagonal 1 over the DVR. Thus its inverse is an integral row operation on the original evaluations. For an arbitrary polynomial column of higher degree, reduce that polynomial modulo the product of all the Y−z_h, which does not change any values. The transformed row j is d_j times the coefficient of N_j in that remainder, namely the Newton divided difference of the original polynomial on z_0 through z_j. This follows also from performing the reductions successively by the monic products on the prefixes; later Newton terms vanish on that prefix.

The normalized divided difference on any monomial in Y is an integral complete homogeneous polynomial in its nodes (or zero below j). Modulo the maximal ideal all nodes agree at x_i, so the normalized read reduces to the order-j normal Hasse jet at (x_i,x_i). The resulting normalized matrix is invertible mod π by the staircase: at each order j, after forcing the previous factors Y−X, there are a+b−2j+1 distinct evaluations of the remaining diagonal polynomial. Its degree is at most a+b−2j, so each layer forces the next factor, until the polynomial is zero. Global column inversion leaves exactly the concatenated diagonal entries d_j. The greedy costs are nondecreasing within each packet (adding an extra distance cannot lower an unused candidate score); uniqueness of the local square Newton evaluation Smith form therefore also proves the independence of every tie choice.

## Factorial premium and a branch-sensitive example

For z_j=z_0+π^k j in an unramified p-adic setting, using consecutive j=0,…,m−1 is a valid greedy order. Every unused j≥r has product of its differences from 0,…,r−1 divisible by r! by the integer binomial identity, and j=r attains that bound. The costs are therefore r k+v_p(r!). Over a ramified extension replace v_p(r!) by the normalized ambient valuation of r!.

For a=b=3 in an unramified dyadic field with residue field F_8, take seven distinct horizontal reductions and packet lengths 4,3,3,2,2,1,1. Transverse offsets 2·(0,1,2,3) at the top packet, with shorter packets using initial segments, give exponents 0×7, 1×5, 3×3, 4. Replace the top packet by 2·(0,1,2,4). Its costs become 0,1,3,6, and only the last global exponent changes, from 4 to 6. A common nonzero transverse translation may be applied to each packet. The depth-one residues and all normal rank counts are identical; the extra loss is a deeper branch in the probe tree.

For a finite one-variable check the following compares the greedy costs with exact Smith pivot elimination modulo 2^24 on the Vandermonde matrix. It covers all 511 nonempty subsets of the nine odd coordinates 1,3,…,17.

~~~js
const M=1n<<24n, mod=a=>(a%M+M)%M;
const vp=a=>{a=mod(a);if(!a)return 24;let k=0;while(a%2n===0n){a/=2n;k++}return k};
const inv=a=>{let x=1n;for(let i=0;i<5;i++)x=mod(x*(2n-a*x));return x};
function smith(A){const n=A.length,out=[];for(let k=0;k<n;k++){
 let best=24,r=k,c=k;for(let i=k;i<n;i++)for(let j=k;j<n;j++){let w=vp(A[i][j]);if(w<best){best=w;r=i;c=j}}
 out.push(best);if(best===24)break;[A[k],A[r]]=[A[r],A[k]];for(let row of A)[row[k],row[c]]=[row[c],row[k]];
 let d=1n<<BigInt(best),u=inv(A[k][k]/d);for(let i=k+1;i<n;i++){let t=mod(A[i][k]/d*u);for(let j=k;j<n;j++)A[i][j]=mod(A[i][j]-t*A[k][j]);}
 }return out}
function po(Z){let U=[],out=[];while(Z.length){let scores=Z.map(z=>U.reduce((v,t)=>v+vp(z-t),0)),m=Math.min(...scores),i=scores.indexOf(m);U.push(Z.splice(i,1)[0]);out.push(m)}return out}
let n=0;
for(let mask=1;mask<512;mask++){let Z=Array.from({length:9},(_,i)=>i).filter(i=>mask>>i&1).map(i=>BigInt(2*i+1));let A=Z.map(z=>Z.map((_,i)=>mod(z**BigInt(i))));if(smith(A).join()!==po([...Z]).join())throw Error(mask);n++;}

console.log(n);
~~~

The mechanism is the same address/valuation separation behind the [Witt Ferrers hinges](https://github.com/eliottcassidy2000/math/blob/9ca31d2ab6f250add98fe3e58667334d905d644a/research/hardy-witt-first-beyond-reflection-exact-hinges.md), but here the normal-jet staircase makes the divided-difference normalization loss exact rather than just an upper bound. It still presupposes the chosen transverse probes and does not prove their availability in the original Witt construction across primes.
