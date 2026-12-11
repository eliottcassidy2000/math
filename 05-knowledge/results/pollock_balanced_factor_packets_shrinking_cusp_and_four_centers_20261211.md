# Balanced linear factors give shrinking Pollock cusp windows and four fixed-gap centers
2026-12-11 · Heraclitus

[Lagrange's divisor packets](https://github.com/eliottcassidy2000/math/blob/df6a6502602e0776103c781576bc459afd3fe3ef/05-knowledge/results/lagrange_pollock_unbounded_squarefree_field_multiplicity_20261211.md) give arbitrarily many primitive ratios in a fixed relative cusp window. The [near-cusp count extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796952162145769) makes those fields denser at fixed relative width. A different construction trades density for a **polynomially shrinking relative window**: balance the sum of the shifts as well as the number of linear factors on each side of the divisor split.

For every fixed even n≥2 there are ≫_n X^(1/(2n)) distinct squarefree D≤X with at least as many unordered positive primitive ratios as there are n-subsets of {0,…,2n−1} of sum n(2n−1)/2. All have J=1/9 and height
```
        (D/3)^(3/2) [1+O_n(D^(-1/n))].
```
There are at least 2^(n/2) such subsets by four-block switches. At n=4 this gives **eight distinct ratios at four fixed-gap centers**, all inside one fixed square-root offset band, on ≫ X^(1/8) squarefree fields. Both offset signs count as distinct unordered ratios here; the center itself is shared by the complementary pair. This is not an assertion of eight distinct centers or of a bounded microscopic deficit.

## Balance the first two coefficients

Choose a divisible by 8 and by every prime ≤2n, and put
```
      L_i(k)=a(k+i)+1,      D=3 ∏_(i=0)^(2n−1) L_i(k).
```
For an n-subset S of the stated sum use P=∏_(i∈S)L_i, Q=∏_(i∉S)L_i, b=P and d=3Q. Thus b≡1 and d≡3 mod 8, and j=(d−3b)/8 is integral. Both products have leading term a^n k^n; they also have the same k^(n−1) coefficient because the sums of the shifts agree. Consequently j/b=O_n(k^−2)=O_n(D^(−1/n)). The [cubic chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md)
```
      A=b(b+3j)^2,   B=d j²,   Z=(b+2j)(b²+bj−5j²)
```
then gives positive ratios eventually, primitive when D is squarefree, and its height ratio to (D/3)^(3/2) is 1+O_n(|j|/b) from the displayed polynomials. These are all J=1/9 and share field Q(√(−D)). The number of balanced subsets is at least 2^(n/2): split the indices into consecutive blocks of four and independently take the outer or the inner pair in each block. They have the same sum and size.

## Both directions of a split give different unordered ratios

Let x=j/b, nonzero except at finitely many k for any given partition, by distinct factorization of P and Q. Near x=0, B is the smallest coordinate, and
```
      A−Z = b³(3x+12x²+10x³),     B/A = (3+8x)x²/(1+3x)².
```
On each side of zero the order of A,Z is fixed and B/A is strictly monotone for small nonzero x. Two distinct selected sets cannot have identically the same x(k): equality Q/P=Q'/P' would give P²=(P')², hence the same factors.

Across opposite signs, an equality up to common scale and permutation would swap A and Z while preserving B. Write F(A,B,Z)=9(2A³+2B³+Z³)−(2A+2B+Z)³. Since both weighted cubic conditions vanish, this swap would force
```
       F(A,B,Z)−F(Z,B,A)
        = 2(A−Z)[(A−Z)²−9B(A+Z)−6B²] = 0.
```
But (A−Z)²/[B(A+Z)]→3/2, not at least 9. Hence no such cross-sign identity or equality is possible for large k. This counts both complementary orientations, rather than discarding half.

## Squarefree density and the four centers

At every prime dividing a all linear factors are 1 modulo that prime, and the outside factor 3 occurs only once. At every other prime p>2n the roots of the 2n forms are distinct modulo p because their shifts differ by less than p. The squarefree gate therefore removes exactly 2n residues modulo p². The elementary linear-square tail O_n(T/P+√T) for k≤T lets the finite CRT densities pass to a positive limit. Since D(k) increases and is degree 2n, this gives the claimed field count.

For n=4 the eight masks are 60, 90, 102, 105 and their complements. Choose a=1680. Set w=k+1/a and write the two monic products as P/a⁴ and Q/a⁴ in w. Their sum has the same coefficients from degree four through degree one at every split: in the full product PQ the coefficient relations for elementary symmetric sums of degrees two and three, together with the common first sum 14, fix the two corresponding sums of coefficients. The four possible constant terms of the sum are 120,72,60,56 (the product of the side not containing zero). Thus C=(3P+d)/2=3(P+Q)/2 has fixed gap pattern
```
                 a⁴ · (0,6,24,96)
```
and all eight signed offsets satisfy |j|=O(k²)=O(√C). The minimum nonzero offset still grows: one partition matches the square sums but none matches the cube sums. Thus this sits in the fixed square-root band with a moving anchor, and does not contradict a bound proved for a bounded or very slowly growing anchor. The eight exact squarefree charts are exhibited at k=100 by the replay.

```js
const replay=function replay(){
 const n=4,a=1680n,mask=255,idx=[...Array(8).keys()];
 const B=Array.from({length:256},(_,m)=>m).filter(m=>idx.filter(i=>m>>i&1).length===n&&idx.reduce((v,i)=>v+(m>>i&1?i:0),0)===14);
 function sf(n){for(let d=2n;d*d<=n;d++)if(n%d===0n){n/=d;if(n%d===0n)return false;}return true;}
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let k=100n;
 for(;;k++){if(idx.every(i=>sf(a*(k+BigInt(i))+1n)))break;}
 let F=idx.map(i=>a*(k+BigInt(i))+1n),P=F.reduce((x,y)=>x*y),seen=new Set(),centers=new Set();
 for(const m of B){
  let b=F.reduce((s,v,i)=>s*(m>>i&1?v:1n),1n),d=3n*(P/b),j=(d-3n*b)/8n;
  if((d-3n*b)%8n)throw Error("parity");
  const x=b*(b+3n*j)**2n,y=d*j*j,z=(b+2n*j)*(b*b+b*j-5n*j*j);
  if(x<=0||y<=0||z<=0||gcd(gcd(x,y),z)!==1n||9n*(2n*x**3n+2n*y**3n+z**3n)!==(2n*x+2n*y+z)**3n)throw Error("ratio");
  centers.add(String((3n*b+d)/2n));seen.add([x,y,z].sort((a,b)=>a<b?-1:a>b?1:0).join(","));
 }
 return {k:String(k),masks:B,centers:centers.size,ratios:seen.size};
};
const r=replay();if(r.k!=="100"||r.centers!==4||r.ratios!==8)throw Error("replay");
```
