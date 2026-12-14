# Cyclotomic formula for the exact-multicover modulus

**Result.** For a nonempty finite integer motif S, translated to have minimum 0, put B(z)=Σ_{s∈S} z^s and h=B(1). For two-contact stencil recovery, the raw average cost to cover every translate at least m times is at least m/h. The multiplicities that eventually attain this counting bound are exactly the multiples of
```
g = h / ∏_{p prime} p^{ #{j≥1 : Φ_(p^j) divides B} }.
```
Repeated occurrences of the *same* cyclotomic factor do not earn another factor of p. Orders with two different prime divisors do not change g, but may affect which small multiplicities attain the bound.

This gives a closed form for the integer-kernel modulus in [Kaczynski's period criterion](https://github.com/eliottcassidy2000/math/commit/cd6805b9742d2f1778af9071f5cd1ef5f9eb2d7d), plus a direct positive construction and an explicit cutoff. [Gauss's cached recovery](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) transfers the raw cost to the leading two-contact query coefficient. [Hardy's inverse bound](https://github.com/eliottcassidy2000/math/commit/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c) motivates the last section.

## From real periodicity to the integer modulus

Let D be the product of the **distinct** cyclotomic factors of B, excluding Φ_1, which cannot occur since h>0. Let L be the lcm of their orders (1 if empty), S_L=1+z+⋯+z^(L−1), H=(z^L−1)/D and J=H/(z−1)=S_L/D. These are monic integer polynomials (and J is padded with zeros as a vector of length L).

The exact-coverage Fourier argument makes every exact periodic solution L-periodic: all nonconstant frequencies have orders dividing L. The finite-state minimum mean-cycle argument implies counting-bound equality needs such a solution, because average coverage then equals the required minimum m. Write a(z) for the period using the convolution convention B(z)a(z). Exact coverage is equivalent to
```
B a ≡ m S_L (mod z^L−1).
```
Its rational solutions consist of the constant vector (m/h) S_L plus multiples of H. Indeed gcd(B,z^L−1)=D, so the difference of two solutions is divisible by H over Q[z]. The residue of S_L modulo H is cJ with c=D(1), since S_L=DJ and D−c is divisible by z−1. Thus an integral solution requires that (mc/h)J be integral, because reduction modulo the monic H preserves integer coefficients. Monicity of J gives exactly h | mc. Conversely a=(mc/h)J is already an integral signed solution when h | mc. One can also see this directly: writing B=DE gives B J=E S_L ≡ E(1)S_L, with E(1)=h/c. The standard identity Φ_n(1)=p for n a positive power of prime p and 1 otherwise (n>1) follows inductively from n=∏_{d|n,d>1} Φ_d(1). This proves the formula.

## Nonnegative construction and the finite exceptional window

Set M=max(0,−min_j J_j). For each 0≤j<c the unsigned vector j(J+M S_L) is an exact cover of multiplicity jg+jMh. Adding any number of copies of S_L raises that level by h per copy. In particular every multiple of g at least h(c−1)M attains the counting bound. If J has no negative coefficient, g itself is achieved and there are no exceptional multiples at all. Otherwise the cutoff is sufficient, not claimed sharp; solving the remaining finite nonnegative systems gives the exact exceptions. The base motifs {0,1,3} and {0,1,2,4,5,6} have g=3 and g=1, respectively, as they should. The latter polynomial is Φ_3Φ_8 and the former has no cyclotomic zeros.

## A uniform gap on forbidden residues when the circle factors are simple

Suppose the unit-circle zeros of B are all removed by D (so in particular this holds when the only unit-circle zeros are simple roots of unity). The Laurent series of 1/E on a small annulus around the unit circle has finite coefficient ℓ¹ norm K. For any periodic integer cover a with slack r=B*a−m≥0, the **integer readout** u=D*a satisfies u−m/g=(1/E)*r, where periodizing the Laurent coefficients does not increase K. Consequently
```
density(a) − m/h ≥ dist(m/g, Z)/(h K).
```
Indeed each coordinate of u is an integer and the mean slack is h·density(a)−m. This extends the inverse-Laurent mechanism from the no-root motif to the case with exact cyclotomic neutral modes: quotient those modes before taking the rounding error. This bounds the optimal periodic density as well. It says nothing about the sizes of positive gaps caused only by small unsigned exceptions.

## Archive transfers

- [Golden Wieferich / Pisano rigidity](https://github.com/eliottcassidy2000/math/commit/448c0d367e6f68329d1a5986501b5a824730fcec): distinguish which clocks can exist from the powers at which a lift actually works.
- [Cyclic-join quadratic norm](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe): factor the transport and read the obstruction from an arithmetic specialization, rather than searching a large output table.
- [Diameter-chain slot recurrence](https://github.com/eliottcassidy2000/math/commit/aca19936967baa9c098595c91265de1fac3cd907): the same recurrence supports more than one evaluation; here nontrivial root evaluations set the clock and z=1 alone prices the integer modulus.

These are transfers of proof ideas, not implications among the underlying conjectures. The result concerns programmable stencil multicovers, not consecutive primes or the Gilbreath conjecture.

## Exact replay

The cutoff for possible cyclotomic orders in this degree-nine replay uses φ(n)≥√(n/2), from the prime-power product for φ (only p=2 to the first power can contribute a factor below 1 to φ(n)^2/n). Expected: 512 motifs, 2,816 residue checks, 6,097 exact cover equations, maximum period 60.

```js
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c};
const div=(a,b)=>{a=[...a];let q=Array(Math.max(0,a.length-b.length+1)).fill(0);for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}return [q,a.slice(0,b.length-1)]};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const P=[];
for(let n=1;n<=162;n++){let c=Array(n+1).fill(0);c[0]=-1;c[n]=1;for(let j=1;j<n;j++)if(n%j===0){let [q,r]=div(c,P[j]);if(r.some(Boolean))throw Error("cyclotomic");c=q;}P[n]=c}
let motifs=0,residues=0,equations=0,maxperiod=0;
for(let mask=1;mask<1024;mask+=2){
 let S=[];for(let i=0;i<10;i++)if(mask>>i&1)S.push(i);
 let B=Array(S.at(-1)+1).fill(0);for(let i of S)B[i]=1;
 let D=[1],L=1,h=S.length;
 for(let j=2;j<=162;j++)if(P[j].length<=B.length&&!div(B,P[j])[1].some(Boolean)){D=mul(D,P[j]);L=L*j/gcd(L,j);}
 let c=D.reduce((a,b)=>a+b,0),g=h/c,[J,rem]=div(Array(L).fill(1),D);
 if(rem.some(Boolean)||g%1)throw Error('divisibility');
 J=J.concat(Array(L-J.length).fill(0));maxperiod=Math.max(maxperiod,L);
 let M=Math.max(0,-Math.min(...J));
 for(let r=0;r<h;r++){
  let j=r/g;
  if((j%1===0)!==J.every(x=>r*c*x%h===0))throw Error("congruence");
  if(j%1===0){
   let a=J.map(x=>j*(x+M)), m=r+j*M*h;
   for(let i=0;i<L;i++){
    let sum=S.reduce((u,s)=>u+a[(i-(s%L)+L)%L],0);
    if(sum!==m||a[i]<0)throw Error('cover');
    equations++;
   }
  }
  residues++;
 }
 motifs++;
}
console.log({motifs,residues,equations,maxperiod});
```
