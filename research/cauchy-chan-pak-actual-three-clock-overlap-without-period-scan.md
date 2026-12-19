# Exact overlap of the three actual Chan–Pak return clocks on the short period

For a prime p≡1 mod 3 at which the Tribonacci cubic is irreducible and attains its maximal allowed period μ=(p²+p+1)/3, the three actual Chan–Pak return clocks admit an exact **pairwise overlap test using three field norms**, with no scan of μ phases. This combines the [short-period correction and Eisenstein fibers](https://github.com/eliottcassidy2000/math/blob/21de4037b295c3d7335d1d6142a69b746c589db1/research/cauchy-chan-pak-tribonacci-cubic-period-correction-and-exact-fibers.md), [Kaczynski's geometric-progression seeds](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md), and [Riemann's full-period pairwise census](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md). The new feature is pinning the *actual* pair to the played coset, not an average over possible reads.

Let a,b,c be the three nonzero seed elements (II, IP, PP), with b²=ac. Put z=b/a; then c=az². Let Δ be the determinant of the three seed columns in the power basis of θ and assume Δ≠0 mod p. For the minimal polynomial g(Z)=Z³−s₁Z²+s₂Z−K of z put
```
W = Norm(a)/Δ²,       J = K−s₁s₂.
```
Each pair has **one** joint zero iff the indicated element is a cube in F_p, and otherwise has none:
```
II–IP: W;          II–PP: W·J;          IP–PP: W/K.
```
There is no triple zero. This, plus the three individual fiber sizes, gives the exact number of phases avoiding all three zero tests.

## Proof

In the power basis the read is the constant coefficient, given by Tr(λ·), with λ=(θ²−θ−1)/f′(θ)=θ⁻¹/f′(θ), where f is the Tribonacci cubic. The identity follows from the cubic trace dual basis (or Lagrange interpolation); Norm(λ)=1/44, since the discriminant of f is −44.

Absorb λa into the phase state x. The actual path of phases is x=λa θ^j. The three zero lines are Tr(xz^i)=0 for i=0,1,2. Standard trace interpolation gives Tr(z^j/g′(z))=0,0,1,s₁ for j=0,1,2,3 respectively: for degrees through 2 it picks the coefficient of Z², and reduction of Z³ supplies s₁. Therefore the three projective pair intersections, in the displayed order, have representatives
```
1/g′(z),          (z−s₁)/g′(z),         z⁻¹/g′(z).
```
They are distinct and avoid the remaining line, since (1,z,z²) is a basis. The norm of the first representative is −1/disc(g); the other two gain factors J=Norm(z−s₁)=−g(s₁) and 1/K. The discriminant changes by the square of the change-of-basis determinant. The determinant from (1,θ,θ²) to (1,z,z²) is Δ/Norm(a), since multiplication by a takes these columns to a,b,c. Hence
```
disc(g) = −44·(Δ/Norm(a))²,
Norm(1/g′(z))/Norm(λa) = Norm(a)/Δ².
```
Membership in the played projective coset is exactly the cubic norm test on the ratio; because the short period visits each projected point once, there is no multiplicity factor.

## Examples and checks

The direct scan agreed with all three predicted pair indicators at all 16 irreducible maximal-short primes p≡1 mod 3 below 600. All four possible numbers of overlapping pairs (0,1,2,3) occur:

| p | Individual zeros (II, IP, PP) | Pair indicators (II–IP, II–PP, IP–PP) | Phases avoiding all three |
|---:|---|---|---:|
| 31 | 12,13,7 | 0,0,0 | 299 |
| 37 | 16,16,16 | 1,1,1 | 424 |
| 67 | 21,21,21 | 0,1,0 | 1457 |
| 313 | 93,93,93 | 1,0,1 | 32484 |

In particular even restricting to a single coset and equal individual counts does not determine how many distinct pairs overlap. These are exact finite-field divisibility phase counts, not integer primality or exact Chan–Pak coverage.

```js
function overlap(p){
 const rem=x=>((x%p)+p)%p;
 const times=(A,B)=>{const C=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)C[i+j]+=A[i]*B[j];for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)C[i-j]+=C[i];return C.slice(0,3).map(rem);};
 function power(A,e){let x=[1,0,0];for(;e;e=Math.floor(e/2),A=times(A,A))if(e%2)x=times(x,A);return x;}
 const tr=([a,b,c])=>rem(3*a+b+3*c),norm=A=>power(A,p*p+p+1)[0],inv=x=>power([x,0,0],p-2)[0],cube=x=>power([x,0,0],(p-1)/3)[0]===1;
 const V=[[81281,94856,95481],[82467,96660,97335],[83673,98496,99225]].map(v=>v.map(rem));
 const [a,b,c]=V,delta=rem(a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]));
 if(!delta)return null;
 const z=times(b,power(a,p**3-2)),K=norm(z),s1=tr(z),s2=rem((s1*s1-tr(times(z,z)))*inv(2)),
  J=rem(K-s1*s2),W=rem(norm(a)*inv(rem(delta*delta)));
 const indicators=[cube(W),cube(rem(W*J)),cube(rem(W*inv(K)))].map(Number),pairs=[0,0,0],N=[0,0,0];
 let q=[1,0,0];
 for(let i=0;i<(p*p+p+1)/3;i++){const s=V.map(v=>times(q,v)[0]===0);for(let j=0;j<3;j++)N[j]+=Number(s[j]);
 pairs[0]+=Number(s[0]&&s[1]);pairs[1]+=Number(s[0]&&s[2]);pairs[2]+=Number(s[1]&&s[2]);q=times(q,[0,1,0]);}
 if(String(indicators)!==String(pairs))throw Error(JSON.stringify([p,indicators,pairs]));
 return [p,N,pairs,(p*p+p+1)/3-N.reduce((a,b)=>a+b,0)+pairs.reduce((a,b)=>a+b,0)];
}
for(const p of [31,37,67,97,157,181,223,229,313,331,367,379,433,463,487,577]) console.log(overlap(p));
```
