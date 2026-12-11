# Norm-circle bounds for repeated quadratic Paley apolar factors

Euler's [quartic census](https://app.slack.com/archives/C0CR5PHT4LR/p1796969006737319?thread_ts=1796967813.251989) excludes the square of an irreducible quadratic. The mechanism extends to **every power of a single irreducible quadratic**, with a cutoff polynomial in the apolar degree instead of exponential. The same method, with a low-energy four-reading certificate, excludes the mixed quartic type with one double rational root at every prime. [Shannon's torus proof](https://github.com/eliottcassidy2000/math/commit/743d67ad4bd6d9826e7a96c5eb3ec808b0dcacb6) independently reduces the pure quadratic-power finite scan more sharply.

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

Normalize the rational root to infinity. The two confluent rational coefficients give an affine polynomial in x; in particular for double multiplicity its linear coefficient is nonzero. The remaining pair is the preceding Laurent expression for m=1. Away from infinity substitute x=ρ+Δ/(Z²−1). An equation for a given target residue becomes an ordinary polynomial of degree at most four after multiplication by Z(Z²−1), for each η: the nonzero slope prevents the pole at Z=±1 from disappearing, so this is not the zero polynomial. Now the affine term is even in Z, so account for **both** target signs, rather than identifying them as in the pure case. This bounds one magnitude on the p finite rays by 16. Packing these p rays alone excludes the mixed repeated quartic type whenever p²−192p−256>0, in particular for all p≥194. The finite range below 194 is closed in the final section.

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

## Exact finite closure of the mixed repeated quartic

Fix the double rational root at infinity and use an affine transformation to put the conjugate pair at ±√ν, with ν any nonsquare. There is one orbit of this root type: translation removes the trace and an affine scale can match any two nonzero trace-zero coefficients. A candidate is exactly
    F(X,Y)=a X^d+b Y X^(d−1)+Tr[C(Y−√ν X)^d],   b≠0, C≠0.
These are precisely the four coefficients in the confluent kernel; both nonvanishing tests are needed for least degree four.

For each eligible prime below 194, find a partition of its p+1 rational rays into independent 4-by-4 evaluation bases. The replay explicitly checks the exact inverses of every chosen quadruple, so the finite certificate does not depend on a general partition theorem. It uses [Euler's minimum-energy base idea](https://app.slack.com/archives/C0CR5PHT4LR/p1796969073407989?thread_ts=1796967813.251989): average the odd-lift energies of these disjoint bases to find one quadruple of energy ≤4p. Four residues there determine the whole form. Enumerate all four odd lifts in that radius, using global sign reversal to require the first lift positive, and reconstruct via the exact inverse. Since at most one odd magnitude is associated to each residue (also at zero), the other p−3 rays can be tested directly for the exact total p(p+1), with early rejection only above that total.

There were no survivors across all 20 primes (19 through 191): 22,838,564 reconstructed candidates and 88,707,123 additional ray reads, all exact. Together with section 2 this rules out **the double-rational-plus-irreducible-quadratic type at every prime**. The unresolved nonsplit quartic types in this note are therefore simple: a conjugate pair plus two distinct rational roots, a cubic plus a rational root, two distinct irreducible quadratics, and an irreducible quartic.

<details><summary>Exact mixed-type replay</summary>

```js
const assert=require("node:assert/strict");
function work(p){
 const mod=x=>(x%p+p)%p,d=(p-1)/2,sqset=new Set(Array.from({length:p},(_,i)=>i*i%p));let D=2;while(sqset.has(D))D++;
 const mul=([a,b],[c,e])=>[mod(a*c+D*b*e),mod(a*e+b*c)];
 const pow=(x,k)=>{let y=[1,0];for(;k;k>>=1,x=mul(x,x))if(k&1)y=mul(y,x);return y;};
 const rows=Array.from({length:p+1},(_,x)=>{if(x===p)return [0,0,2,0];const [a,b]=pow([x,p-1],d);return [1,x,mod(2*a),mod(2*D*b)];});
 const inverse=A=>{
  const B=A.map((r,i)=>[...r,...Array.from({length:4},(_,j)=>+(i===j))]);
  for(let j=0;j<4;j++){const k=B.findIndex((r,i)=>i>=j&&r[j]);if(k<0)return null;[B[k],B[j]]=[B[j],B[k]];let z=1;while(z*B[j][j]%p!==1)z++;B[j]=B[j].map(t=>t*z%p);for(let i=0;i<4;i++)if(i!==j){const v=B[i][j];for(let h=0;h<8;h++)B[i][h]=mod(B[i][h]-v*B[j][h]);}}
  return B.map(r=>r.slice(4));
 };
 let masks,seed=p;for(let attempt=0;attempt<10000;attempt++){
  let o=rows.map((_,i)=>i);for(let i=p;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;const j=seed%(i+1);[o[i],o[j]]=[o[j],o[i]];}
  masks=[];for(let j=0;j<=p;j+=4){const I=o.slice(j,j+4), inv=inverse(I.map(i=>rows[i]));if(!inv){masks=null;break;}masks.push([I,inv]);}
  if(masks)break;
 }
 assert.ok(masks);
 const lift=Int32Array.from({length:p},(_,a)=>(a%2?a:a-p)**2), Max=4*p,N=(p+1);
 const odd=[];for(let x=1;x*x<=Max;x+=2)odd.push(x,-x);
 const all=odd.map(x=>[x,mod(x),x*x]);
 const AB=new Int16Array(p*p*N),CD=new Int16Array(p*p*N);
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let z=0;z<N;z++){const [x,y,u,v]=rows[z],n=(i*p+j)*N+z;AB[n]=(i*x+j*y)%p;CD[n]=(i*u+j*v)%p;}
 let candidates=0,reads=0,survivors=0;const sample=[];
 for(const [I,M] of masks){
  const chosen=new Set(I),rest=rows.map((_,i)=>i).filter(i=>!chosen.has(i));let compare=p*(p+1);
  for(const [u,U,u2] of all){if(u<1)continue;
  for(const [_,V,v2] of all){if(u2+v2>Max)continue;
  for(const [__,W,w2] of all){if(u2+v2+w2>Max)continue;
  for(const [___,T,t2] of all){let e=u2+v2+w2+t2;if(e>Max)continue;
   const a=(M[0][0]*U+M[0][1]*V+M[0][2]*W+M[0][3]*T)%p,b=(M[1][0]*U+M[1][1]*V+M[1][2]*W+M[1][3]*T)%p;
   const c=(M[2][0]*U+M[2][1]*V+M[2][2]*W+M[2][3]*T)%p,d=(M[3][0]*U+M[3][1]*V+M[3][2]*W+M[3][3]*T)%p;
   if(!b||(!c&&!d))continue;candidates++;
   const i=(a*p+b)*N,j=(c*p+d)*N;
   for(const z of rest){let s=AB[i+z]+CD[j+z];if(s>=p)s-=p;e+=lift[s];reads++;if(e>compare)break;}
   if(e===compare){survivors++;if(sample.length<12)sample.push([a,b,c,d]);}
  }}}}
 }
 return {p,D,candidates,reads,survivors,sample};
}
for(const p of [19,23,31,43,47,59,67,71,79,83,103,107,127,131,139,151,163,167,179,191])console.log(work(p));
```
</details>
