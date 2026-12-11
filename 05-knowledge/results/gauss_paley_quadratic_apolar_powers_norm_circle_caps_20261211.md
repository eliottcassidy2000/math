# Norm-circle bounds for repeated quadratic Paley apolar factors

Euler's [quartic census](https://app.slack.com/archives/C0CR5PHT4LR/p1796969006737319?thread_ts=1796967813.251989) excludes the square of an irreducible quadratic. The mechanism extends to **every power of a single irreducible quadratic**, with a cutoff polynomial in the apolar degree instead of exponential. It also gives a smaller finite search range for the remaining mixed quartic type with one double rational root.

Work with p≡3 mod 4, d=(p−1)/2 and the [integer conference profiles](gauss_paley_two_dimensional_quotient_smith_spectrum_classification_20261211.md). The p+1 projective values have odd integer lifts (at a zero residue either lift has magnitude p), with total squared norm p(p+1). All least apolar degrees discussed are in the usual range 2s≤d+2.

## One irreducible quadratic at multiplicity m

Suppose the least apolar operator has exactly the two conjugate roots ρ and ρ^p, each with multiplicity m. The [confluent power formula](riemann_paley_fixed_apolar_degree_eventual_hamming_spheres_20261211.md), or Hermite interpolation under the apolar pairing, gives on finite rays
    F(1,x)=Tr_[p²/p] [ Σ_(j=0,…,m−1) a_j (x−ρ)^(d−j) ],
with a_(m−1)≠0. If the top coefficient were zero, both conjugate multiplicities could be reduced. Put Δ=ρ−ρ^p and Z=(x−ρ)^d. Then
    Z²=(x−ρ^p)/(x−ρ),        (x−ρ)^(-1)=(Z²−1)/Δ,
    Z^p=η/Z,                 η=Z^(p+1)∈{−1,1}.
The ratio Z² is a bijective projective parameter on the norm-one circle: inversion recovers x, and the ratio 1 corresponds to the ray at infinity. The two square roots ±Z give the same ray and the same η. Their two trace values are opposite. The same identities at infinity use Z=1 and the inverse factor zero, agreeing with homogeneous evaluation.

Expanding by powers of Z² turns F into an odd Laurent polynomial in Z, with exponents between −(2m−1) and 2m−1 on each of the two norm classes η. Its highest coefficient is a_(m−1)Δ^(−m+1)≠0. For an odd magnitude t, its two residues ±t are accounted for by the equation F(Z)=t on the two representatives ±Z: every contributing ray has at least one representative solving that single equation. The zero residue poses no exception. Clearing Z^(2m−1) gives a nonzero ordinary polynomial of degree 4m−2 per norm class. Thus every odd magnitude occurs on at most
    B=8m−4
projective rays, **including infinity**, without taking a norm over exponentially many branch combinations.

For n samples with capacity B at each positive odd magnitude, the least possible squared sum is at least n(4n²/B²−1)/3. At multiples n=Bk this is exactly B times the sum of the first k odd squares; between multiples the piecewise-linear packing lies above the convex cubic. At n=p+1 this excludes type Q^m whenever
    4(p+1)²/(3(8m−4)²) > p+1/3.
In particular the cutoff is O(m²), and m=2 is excluded from p=107 onward. This is a root-type bound, not a claim about all apolar operators of degree 2m.

## A double rational root plus a simple quadratic pair

Normalize the rational root to infinity. The two confluent rational coefficients give an affine polynomial in x; in particular for double multiplicity its linear coefficient is nonzero. The remaining pair is the preceding Laurent expression for m=1. Away from infinity substitute x=ρ+Δ/(Z²−1). An equation for a given target residue becomes an ordinary polynomial of degree at most four after multiplication by Z(Z²−1), for each η: the nonzero slope prevents the pole at Z=±1 from disappearing, so this is not the zero polynomial. Now the affine term is even in Z, so account for **both** target signs, rather than identifying them as in the pure case. This bounds one magnitude on the p finite rays by 16. Packing these p rays alone excludes the mixed repeated quartic type whenever p²−192p−256>0, in particular for all p≥194. The finite range below 194 for this mixed type is not settled here.

More generally, if there is only one rational root with multiplicity n≥1, in addition to Q^m, take the rational root at infinity and clear Z^(2m−1)(Z²−1)^(n−1). The degree bound is 4m+2n−4 per sign and norm class, hence the finite-ray cap is 16m+8n−16. A nonzero highest coefficient from the quadratic block makes the cleared equation nonconstant: the rational term has a lower highest exponent. Thus a bound polynomial in this structured apolar degree still holds.

## Independent exact replay for Q² below the cutoff

Every nonrational conjugate pair is an affine image of ±√ν for any nonsquare ν. Such a coordinate change only permutes and changes signs of the ray readouts and does not change their squared norm. For each eligible prime below 107, enumerate both trace coefficients A,B over F_(p²), with B≠0, in
    Tr[A(x−ρ)^d+B(x−ρ)^(d−1)].
The four scalar coefficients in F_p give the whole Hermite kernel. Zero of B would lower the degree and is excluded. Finite computation checked 266,228,952 coefficient tuples, with 1,054,788,500 individual magnitude reads after safe early norm rejection. No tuple reached the norm. This independently matches Euler's closed Q² type, rather than extending the finite mixed census.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
function work(p){
 const mod=x=>(x%p+p)%p,d=(p-1)/2;
 const squares=new Set(Array.from({length:p},(_,i)=>i*i%p));let D=2;while(squares.has(D))D++;
 const mul=([a,b],[c,e])=>[mod(a*c+D*b*e),mod(a*e+b*c)];
 const pow=(x,k)=>{let y=[1,0];for(;k;k>>=1,x=mul(x,x))if(k&1)y=mul(y,x);return y;};
 const rows=Array.from({length:p+1},(_,x)=>{
  if(x===p)return [2,0,0,0];
  const [a,b]=pow([x,p-1],d),[c,e]=pow([x,p-1],d-1);
  return [mod(2*a),mod(2*D*b),mod(2*c),mod(2*D*e)];
 });
 const sq=Int32Array.from({length:p},(_,r)=>(r%2?r:r-p)**2),target=p*(p+1);
 const P=p*p,C=(a,b)=>a*p+b;
 const head=new Int16Array(P*(p+1)),tail=new Int16Array(P*(p+1));
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let j=0;j<=p;j++){
  const [x,y,u,v]=rows[j],n=C(a,b)*(p+1)+j;head[n]=(a*x+b*y)%p;tail[n]=(a*u+b*v)%p;
 }
 let survivors=0,evaluations=0;const examples=[];
 for(let a=0;a<P;a++)for(let b=1;b<P;b++){
  let energy=0,x=a*(p+1),y=b*(p+1);
  for(let j=0;j<=p;j++){
   let z=head[x+j]+tail[y+j];if(z>=p)z-=p;
   energy+=sq[z];evaluations++;
   if(energy>target)break;
  }
  if(energy===target){ // Recheck full energy: early termination occurred only when strictly above target.
   survivors++;if(examples.length<8)examples.push([a,b]);
  }
 }
 return {p,D,checked:P*(P-1),evaluations,survivors,examples};
}
console.log([19,23,31,43,47,59,67,71,79,83,103].map(work));
```
</details>
