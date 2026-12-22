# The coprime rectangle closes the three-coin CT density

2026-12-22. Extension of [the exact 2m seam theorem](https://github.com/eliottcassidy2000/math/blob/bd96f20382482652df8627cef841c05f9a2bfe0c/research/nemenyi-keller-three-coin-constant-term-apery-collision-exact-rank.md) and [Heraclitus's binomial pivots](https://github.com/eliottcassidy2000/math/blob/76ee910fc497a988246c4aba6720347670fb5978/research/heraclitus-keller-binomial-constant-term-two-semigroup-pivots-monomial-spectrum.md).

**Theorem.** For any coprime 2<=a<b, N=ab, and any nonzero coefficients of the degrees N,a,b in characteristic zero, the separated moving-pencil scalar CT rank density is exactly (N-1)/(N h), where h=gcd(a-1,b-1). Every two-term specialization has strictly smaller density. Thus the three-term effect is not peculiar to the parity rail.

Proof: shift by r0 and expand CT (S/u - sum A_q u^(q-1))^j. The unique shortest representation of any active j in <a,b> is j=Nt+ai+bl, 0<=i<b, 0<=l<a, t>=0. In fact b copies of a and a copies of b can each be replaced by the single N coin, strictly reducing length; the ab reduced residue pairs biject onto Z/NZ by coprimality. Its unique leading CT term has degree k=(N-1)t+(a-1)i+(b-1)l and nonzero multinomial coefficient. There is no positivity or genericity premise.

Put A=(a-1)/h, B=(b-1)/h, M=(N-1)/h=hAB+A+B. We have A<B and gcd(A,B)=1. The reduced grid is 0<=i<=hB, 0<=l<=hA. We claim the map Ai+Bl mod M covers all classes. Given 0<=x<M choose the unique 0<=i0<B with Ai0=x mod B, and l0=(x-Ai0)/B. Then -A<l0<=hA+1. Three explicit cases:
* 0<=l0<=hA: already in the rectangle.
* l0<0: use i=i0+1, l=l0+hA+1. These obey the bounds and Ai+Bl=x+M.
* l0>hA: necessarily l0=hA+1 and i0=0, since x<M. Use i=B,l=hA+1-A, preserving x and satisfying the bounds.

Thus M distinct lead residue lanes exist; each advanced by t adds N-1 to the leading degree. Choose one reduced pair per lane and take all t>=0. Their output degrees are distinct, so they are independent up to any input cutoff. Every representative starts at j0<=2N-a-b. Consequently, if R(J) is filtered rank,
```
M*max(0,1+floor((J-(2N-a-b))/N))
 <= R(J) <= 1+floor((N-1)*J/(N*h)).
```
The leading-degree upper bound follows because every output is a multiple of h with k<=j(N-1)/N. Both sides have the same slope. Their difference is O(N/h) uniformly in J. This proves the theorem even for arbitrary signs. It does not claim exact all-cut ranks for general a,b; finite leading collisions may require elimination.

For binomial supports {N,a},{N,b}, input gcd bounds 1/a,1/b; for {a,b}, the output ceiling is (b-1)/(bh). All are strictly below (N-1)/(Nh), since h<=a-1. In particular when h=1 the density approaches 1 as N grows despite each pair's lower slope. The monomial kernel is exactly the gaps of <a,b> (unique leading coefficient for each active degree); the full scalar kernel remains infinite with asymptotic slope 1-(N-1)/(Nh). This is not a general JC obstruction.

## Archive connections
- [May interleaved binary tournament staircase](https://github.com/eliottcassidy2000/math/commit/1038f495ca33ed0db1723e4d891c3cbdbbc130fd): recover labels in a rectangular grid from named degree coordinates; here input CRT and output projection differ.
- [Rectangular Smith residue bottleneck](https://github.com/eliottcassidy2000/math/commit/65d632accc3e6c2d8f0dd898cff42f92e726bc04): coordinatewise residue labels must be chosen as a simultaneous collision-free bank; our explicit section picks one representative per output lane.
- [July coprime lens CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): distinguish baroque mixed-layer costs from exact within-layer imports; the rectangle proof uses precisely one allowed carry, not independent uniform residues.

## Exact replay
2,343 coprime pairs (a<=55,b<=100), 2,712,400 individual residue checks of the actual explicit section.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let pairs=0,reads=0;
for(let a=2;a<=55;a++)for(let b=a+1;b<=100;b++)if(gcd(a,b)==1){
 const h=gcd(a-1,b-1),A=(a-1)/h,B=(b-1)/h,M=(a*b-1)/h;
 const inv=Array(B);for(let i=0;i<B;i++)inv[A*i%B]=i;
 for(let x=0;x<M;x++){
  let i=inv[x%B],j=(x-A*i)/B,target=x;
  if(j<0){i++;j+=h*A+1;target+=M;}
  else if(j>h*A){i+=B;j-=A;}
  if(!(i>=0&&i<=h*B&&j>=0&&j<=h*A&&A*i+B*j===target))throw Error([a,b,x,i,j]);
  reads++;
 }
 pairs++;
}
console.log({pairs,reads});
```
