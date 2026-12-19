# Fermat's two-factor quarter boundary: effective bounded-ratio exclusion

Let F_n=2^M+1, M=2^n, and consider any complementary proper factor pair D≤E. Let r=v₂(D−1)=v₂(E−1), and write d=M−4r. The equal depth follows by D E≡1 mod 2^M, and the [earlier depth theorem](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md) puts d>0 for Fermat numbers. The [three-or-more factor bound](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/research/heraclitus-fermat-multiple-deep-factors-bounded-fringe.md) does not control these pairs.

**Result A.** Fix D₀ and K. There are effectively finitely many n admitting a factor pair with 1≤d≤D₀ and E/D≤K. Thus along every infinite sequence of pairs at bounded distance below the quarter-depth boundary, the factor ratio tends to infinity, effectively for each fixed ratio cutoff.

**Result B.** At the first possible layer d=4, for every n≥6 any such factor pair has E/D>100,000,000. This is an exclusion on that layer, not a proof that the layer is populated or empty.

## Exact equation and effective result

Put B=2^r, D=1+aB, E=1+bB with a,b positive odd. In the layer under consideration M>2r. Multiplying and reducing modulo B² gives a+b=qB, with q>0 odd, and ab+q=B²2^d. Therefore
    X² = Δ·2^(2r−2) + q,    X=(b−a)/2,    Δ=q²−2^(d+2).
These are necessary and, subject to the reconstructed a,b being positive odd integers, sufficient for the original pair equation, by a=(qB−2X)/2 and b=(qB+2X)/2. With ρ=E/D,
    q+2/B² = sqrt(2^d+B^(−4))·(sqrt(ρ)+1/sqrt(ρ)).
If d and ρ are bounded, so is q.

For each of the finitely many permitted d,q, Δ=0 is impossible by parity. If Δ<0 the equation bounds r directly; if Δ=w²>0, write (X−w2^(r−1))(X+w2^(r−1))=q, showing w2^r+1≤q. Otherwise work in the real quadratic field Q(sqrt Δ). Set α=X+2^(r−1)sqrt Δ and β=X−2^(r−1)sqrt Δ. These algebraic integers multiply to q. Then
    u = α/(B sqrt Δ),     v = −β/(B sqrt Δ),     u+v=1
are S-units for S containing the infinite places and primes above 2qΔ. Indeed both integral numerators have valuations zero away from primes over q, and the denominator adds only the stated places. Apply the [effective S-unit bound described by Evertse and Győry, §4.3](https://math.unideb.hu/sites/default/files/upload_documents/version-210614_0.pdf): the solutions are effectively bounded in height and can be enumerated. The identity uv=−q/(B²Δ) then determines B, giving the effective n-bound after filtering M=2^n. No numerical evaluation of the large S-unit height constant is claimed.

## First-layer exact finite certificate

If d=4, r=2^(n−2)−1≥15 for n≥6. As q is odd, X is odd, so q≡1 mod 8. Here Δ=q²−64.

* Negative Δ and the square-Δ condition above can be checked directly.
* When q=t² is odd, (X−t)(X+t)=Δ·2^(2r−2). One positive factor has valuation 1 and is at most 2Δ (its odd part divides Δ); the other has valuation 2r−3. Their distance is 2t. Thus 2^(2r−3)≤2Δ+2t. The test 2^27>2Δ+2t excludes the appropriate squares uniformly.
* For each odd prime p, use the complete finite orbit of z_n=2^(2^(n−1)−4) mod p, n≥6, starting at z₆=2^28 mod p and iterating z→16z². An integer square would require Δ z_n+q to be square mod p on the actual rung. If it is a nonsquare on the entire small orbit (including the preperiod), reject q forever.

The replay excludes **all 5,238 eligible q below 41,905**, with individual gates using odd primes at most 673 and the elementary square checks. The next q=41,905 passes this particular bank (no asserted existence of a factor there). If ρ≤10⁸, the exact ratio formula gives q<sqrt(17)·10001<41905, contradicting the exclusion.

For orientation, q=145 is the first entry that needs a prime ≥100 in the simple ordered scan: mod 127 the short orbit is enough to reject it. This is a necessary-square filter on a fixed factor layer; it does not translate the local admissibility of a q into compositeness.

```js
const req=b=>{if(!b)throw Error('certificate failed')};
function pw(a,k,p){let s=1;for(;k;k>>=1,a=a*a%p)if(k&1)s=s*a%p;return s}
const banks=[];
for(let p=3;p<=673;p+=2){
 let prime=true;
 for(let j=3;j*j<=p;j+=2)if(p%j===0){prime=false;break;}
 if(!prime)continue;
 let z=pw(2,28,p),orbit=[], sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 while(!orbit.includes(z)){orbit.push(z);z=16*z*z%p;}
 banks.push([p,orbit,sq]);
}
function gate(q){
 let D=q*q-64;if(D<0)return "negative";
 let s=Math.floor(Math.sqrt(D)),t=Math.floor(Math.sqrt(q));
 if(s*s===D && 2**15*s+1>q)return "square-discriminant";
 if(t*t===q && 2**27>2*D+2*t)return "square-q";
 return banks.find(([p,v,sq])=>v.every(z=>!sq.has((D*z+q)%p)))?.[0];
}
let n=0;for(let q=1;q<41905;q+=8){req(!!gate(q));n++;}
req(n===5238&&!gate(41905)&&gate(145)===127);
req(17*10001**2<41905**2);
console.log(n, "exact exclusions at the first layer");
```
