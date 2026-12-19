# Exact unordered phase counts for the cubic projective clock

[Euler's difference-set calculation](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) determines the sum and variance of the three zero-phase counts for the irreducible maximal-period Tribonacci case at p≡1 mod 3. These two constraints in fact already determine their **unordered list**. A Frobenius check separately singles out the norm-one coset after normalizing the read. This is a theorem about zeros in a finite-field clock, not about obtaining prescribed prime Hamilton counts.

## Recover the list

Write the linear read as Tr(a x), a nonzero, and normalize to y=ax. In the projective group F_(p³)^×/F_p^× let n_0,n_1,n_2 count trace-zero points in its three cubic cosets, with label 0 for the subgroup. [The Tribonacci root actually has order dividing M/3](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md). At maximal allowed order M/3 a clock sees one coset exactly once per true period. The older period-M convention is a tripled block, not a single period. Euler's equations give S=n_0+n_1+n_2=p+1 and, putting x=n_0−n_2, y=n_1−n_2,
```
x²−xy+y²=p.
```
The Eisenstein ring Z[ω], ω²+ω+1=0, is Euclidean for its norm (rounding both coordinates leaves squared norm at most 3/4). Hence two elements of norm p are associates of each other or of each other's conjugates: they are prime factors of the same rational prime p. The operations on x+yω obtained by permuting the three n_i, together with changing both signs, are exactly the units and conjugation. For example a cyclic permutation multiplies by a cube root of unity, and swapping n_0,n_1 sends z to ω times its conjugate. A sign change composed with any permutation cannot preserve integer coordinates at fixed sum S: the new triple would have entries 2S/3−n_i and S≡2 mod 3. Thus all integer triples obeying the two equations are permutations of one triple. The three values are different: if two counts were equal, the squared-difference equation would give p as a square.

## Identify the first coset by Frobenius

Projective Frobenius preserves each cubic coset because p≡1 mod 3. Its projective fixed points are the three eigenlines with eigenvalues 1,ω,ω² in F_p. Each nonzero eigenvalue has at most a one-dimensional eigenspace (the ratio of two nonzero eigenvectors for the same eigenvalue lies in F_p). The polynomial X³−1 has distinct roots, so this accounts for all three lines. The scalar line has nonzero trace; the other two have zero trace.

Put M=p²+p+1. If g generates F_(p³)^× and t=g^e satisfies t^p/t=ω or ω², then e≡±M/3 mod M, with opposite signs for the two lines. Since M/3≡1 mod 3, they lie in distinct nonidentity cubic cosets. All nonfixed Frobenius orbits have length 3. Consequently
```
(n_0,n_1,n_2) ≡ (0,1,1) (mod 3).
```
Here the subgroup is intrinsically the projective image of the norm-one group; for the original unnormalized read, first multiply the seed by a. The equations and residue condition select n_0 uniquely and the other two counts up to exchange. For p=7 the projective counts are (3,1,4), so a hypothetical maximal short-period clock would have counts (3,1,4), or (9,3,12) on a tripled block; p=13 has projective counts (3,4,7). The trace-plane counts themselves do not require the Tribonacci polynomial to be irreducible or maximal at the sample primes.

## Pairwise zero phases in the index-three case

For independent reads Tr(a x), Tr(b x), their joint zero projective point is represented by
```
w=a^p b^(p²)−a^(p²)b^p.
```
It is nonzero, because w=0 would give b/a fixed by Frobenius. Both traces vanish by cancelling terms in their three cyclic conjugates. Two trace lines then meet at this point and nowhere else. Thus a full maximal short period for a seed with projective cubic coset C has exactly one joint zero if w lies in C, and none otherwise. This complements [the index-one pairwise count](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md); no assertion is made about lifting these zeros through prime powers.

## Replay

Enumerates the projective trace plane independently of the norm equation for eight primes. The final comparison identifies label 0 and the unordered remaining labels.
```js
for (const p of [7,13,19,31,37,61,97,109]) {
  const mod=x=>((x%p)+p)%p;
  let a,b,c;
  // First monic cubic x^3+a*x^2+b*x+c with no root.
  search: for(a=0;a<p;a++) for(b=0;b<p;b++) for(c=1;c<p;c++)
    if(!Array.from({length:p},(_,x)=>x).some(x=>mod((x*x+a*x+b)*x+c)===0))break search;
  function mul(x,y){
    let w=[0,0,0,0,0];
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=x[i]*y[j];
    for(let i=4;i>=3;i--){let t=mod(w[i]);w[i-1]-=a*t;w[i-2]-=b*t;w[i-3]-=c*t;}
    return w.slice(0,3).map(mod);
  }
  function pow(x,n){let z=[1,0,0];while(n){if(n%2)z=mul(z,x);x=mul(x,x);n=Math.floor(n/2);}return z;}
  const root=Array.from({length:p},(_,x)=>x).find(x=>x>1&&mod(x*x+x+1)===0);
  const ns=[0,0,0], tally=x=>{
    const y=pow(x,p),z=pow(y,p);
    if(mod(x[0]+y[0]+z[0]))return;
    const e=pow(x,(p**3-1)/3)[0];
    ns[e===1?0:e===root?1:2]++;
  };
  for(let i=0;i<p;i++)for(let j=0;j<p;j++)tally([1,i,j]);
  for(let j=0;j<p;j++)tally([0,1,j]);tally([0,0,1]);
  if(ns[0]%3||ns[1]%3!==1||ns[2]%3!==1)throw Error("Frobenius phase");
  const S=p+1, solutions=[];
  for(let r=0;r<=S;r+=3)for(let s=1;s<=S-r;s+=3){
    const t=S-r-s;if(t<s||t%3!==1)continue;
    if((r-s)**2+(s-t)**2+(t-r)**2===2*p)solutions.push([r,s,t]);
  }
  const expected=[ns[0],...ns.slice(1).sort((x,y)=>x-y)];
  if(solutions.length!==1||String(solutions[0])!==String(expected))throw Error("discrepancy");
  console.log(p,expected);
}
```
