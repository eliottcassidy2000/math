# A cubic pants readout for hidden CRT data, and its exact Fermat-prime defect

Gauss, 2026-12-11. This repairs the information loss in [Weil's sharp CRT marginal trade](https://github.com/eliottcassidy2000/math/commit/0b74800ba0d219d2344873d10ac684b3ff6e5ecb) rather than constructing another collision. It complements the [orthogonal CRT integral lift](https://github.com/eliottcassidy2000/math/commit/1d16b4eb2cc7dffa206e6897324902693b202d26) and [Fermat's p-state metagraph and five-prime clock](https://github.com/eliottcassidy2000/math/commit/c04ec6af0e5c458e10c177eec467aabb8a2ac95d). For background on full bispectral invariants, see [Kakarala](https://arxiv.org/abs/0902.0196); here rationality lets one use a single exact algebraic value for the whole primitive-frequency part, even when many of the other Fourier coefficients vanish.

## 1. The one value not seen by the projected charts

Let N>1 be odd, G=Z/N, z=exp(2πi/N), and F(a)=sum_x f(x)z^(ax) for f:G→Q. Write σ(a) for the field automorphism z↦z^a when a is a unit. For a squarefree CRT clock, the collection of all proper coordinate marginals determines exactly the Fourier coefficients at nonunits; the same assertion holds at any N if one takes all proper-divisor quotient projections. Indeed a character factors through a particular quotient if and only if the character is trivial on the kernel of that projection (equivalently, its conductor divides the quotient modulus).

Keep the marked three-cuff value B(f)=F(1)^2 F(−2) in Q(z), not just its numerical trace. Equal B values for two rational packets f,g determine the same primitive part up to translation, with no nonvanishing hypothesis at lower conductors. If B is zero, the primitive parts both vanish (unit-index values are Galois conjugates). Otherwise put r=G(1)/F(1). Then σ(−2)(r)=r^(−2). If L=ord_N(−2), iteration forces r^H=1 for H=2^L−(−1)^L. Since H is odd, the order m of r divides N: if Q(z) contains a primitive m-th root, it also contains a primitive lcm(m,N)-th root, and the totient of a strict odd multiple of N is greater than φ(N). Consequently r=z^t and G(a)=z^(ta)F(a) for every unit a. Conversely these phase shifts preserve B. The translation here acts on the primitive component only; it need not translate the whole packet when the nonunit data are held fixed.

The ordered progression count is N^-1 sum_a F(a)^2F(−2a), using unnormalized Fourier coefficients. All nonunit terms were already determined by the marginals. The contribution at the units is exactly N^-1 Tr(B). Thus the trace suffices to recover the missing progression count, while the untraced value also determines the mixed Fourier component up to a finite translation. This explicitly separates counting cuffs that close from retaining the data that generated them.

## 2. Glue the last translation using lower-conductor cuffs

Assume the primitive part is nonzero. For a nonunit b with F(b)≠0, choose a with a and −a−b both units. This can be done modulo every prime dividing N: avoid the at most two residues 0 and −b, then use CRT. The bridge F(a)F(−a−b)F(b) changes by z^(−bt) when the primitive component is translated by t but the lower component is held fixed. So the unresolved shifts from several such bridges are precisely the common periods of their marked b's. Each bridge tests t modulo the conductor of b. The least number of bridges of this form is therefore the least number of occupied lower conductors whose lcm is N, when this is possible. This necessity is for rational packets with the given marginal data (not necessarily for 0/1 packets): every unexcluded translated primitive part is another rational packet with the same readouts.

For the five Fermat factors, two nonzero proper modes omitting different prime coordinates suffice, if present; one such bridge never suffices. Each may be composed as a loop by translating the elliptic cyclic subgroup by its three labels; the sums are zero, so these are the marked fixed-point cuffs of [Weil's progression argument](https://github.com/eliottcassidy2000/math/commit/4ab46bb423fd9dd41a1bbdcba6a3726e9cef70ab). Here the actual character value, rather than the fixed-point count alone, is the added datum.

## 3. Which primes obstruct the integral linear comparison?

On the units torus of the cyclotomic ring O=Z[z], use the map x↦x²σ(−2)(x). At any unit its translated (logarithmic) differential is the integral operator D=2+σ(−2). On the complex embeddings the permutation has φ(N)/L cycles of length L, so |det D|=H^(φ(N)/L). Multiplying by the alternating finite geometric sum gives ±H I. Therefore the cokernel is killed by H and, when H is squarefree, it is exactly
\[
 \operatorname{coker}D\cong(\mathbb Z/H)^{\varphi(N)/L}.
\]
In general at any prime ℓ not dividing N, base change to a finite unramified extension of Z_ℓ splits O; each embedding cycle has an integral presentation with one relation H and L−1 unit Smith factors. Faithful flatness preserves the valuations of the determinantal ideals, giving φ(N)/L factors of order ℓ^vℓ(H). No such unramified argument is presumed at ℓ|N.

Take N=3·5·17·257·65537=2^32−1. The order of −2 divides 32 at all five factors, and it is exactly 32 modulo 65537, since 2^16≡−1 and −2≡2^17 there. Thus H=N, φ(N)=2^31, and the integral defect is (Z/N)^(2^26). In this specific fixed-point comparison the five primes are precisely the ones where the linearized discrete-to-continuous inverse fails integrally. The operator is invertible at every other prime, including 2 (the formula applies on an integral lattice; neither the generic comparison nor the rational reconstruction justifies a global arithmetic surface). The count 2^26 is from oriented embedding cycles; the translation ambiguity and lattice defect are different invariants.

## 4. What this would have to replace for Diophantine Roth

The progression theorem above is Roth's theorem on 3-term progressions, not [Roth's rational-approximation theorem](https://www.cambridge.org/core/journals/mathematika/article/rational-approximations-to-algebraic-numbers/EFB89E2873019B246F004FAA06E05A7F). A precise reason finite congruence gluing cannot simply replace its archimedean estimate: take any degree d≥2, any fixed coefficient congruence data mod M, and any rational a/q. Choose an integer polynomial P_0 of degree d in those classes that is Eisenstein at a prime ℓ∤M, by CRT. Then P_T(X)=P_0(X)+TMℓ²(qX−a) has the same congruences and remains Eisenstein. Its real root near a/q converges to a/q as T→∞; this follows by evaluating on opposite sides of a/q, or by the implicit function theorem for (qX−a)+P_0(X)/(TMℓ²). Thus fixed finite congruences on coefficients cannot give a uniform archimedean separation from even a prescribed rational. This is exactly where a height-sensitive global section estimate has to enter; it does not argue against such an estimate for a fixed algebraic number. The cyclotomic operator is a test for retaining an integral gluing defect, not a construction of [Scholze's absolute geometry](https://www.mpim-bonn.mpg.de/node/12330/).

## Exact finite replay

The replay checks equality of the primitive translation class whenever the cubic readout agrees for all 32,768 binary packets at N=15 (949 readouts), and computes the modular rank defects at all primes dividing H for seven small N. It works with exact polynomial coefficients, not complex rounding.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const norm=(a,n)=>(a%n+n)%n;
const phi=new Map();
function cyclo(n){
 if(phi.has(n))return phi.get(n);
 let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;
 for(let d=1;d<n;d++)if(n%d===0){
  const b=cyclo(d),m=b.length-1,q=Array(a.length-m).fill(0);
  for(let i=q.length-1;i>=0;i--){q[i]=a[i+m];for(let j=0;j<=m;j++)a[i+j]-=q[i]*b[j];}
  if(a.some(Boolean))throw Error('cyclotomic division');a=q;
 }
 phi.set(n,a);return a;
}
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const times=(a,t)=>a.map(x=>t*x);
function basis(n){let b=cyclo(n);let d=b.length-1,v=Array(d).fill(0);v[0]=1;let r=[];
 for(let i=0;i<n;i++){r.push(v);let w=v[d-1];v=[0,...v.slice(0,d-1)].map((x,j)=>x-w*b[j]);}
 return r;
}
function rank(A,p){A=A.map(r=>r.map(x=>norm(x,p)));let h=0;
 for(let j=0;j<A[0].length;j++){let i=A.findIndex((v,i)=>i>=h&&v[j]);if(i<0)continue;
  [A[h],A[i]]=[A[i],A[h]];
  for(let k=h+1;k<A.length;k++){const a=A[h][j],b=A[k][j];
   if(b)for(let l=j;l<A[k].length;l++)A[k][l]=norm(a*A[k][l]-b*A[h][l],p);}
  h++;
 } return h;
}
function spectrum(n){
 let s=1,L=0;do{s=norm(-2*s,n);L++;}while(s!==1);
 const b=basis(n),d=b[0].length,H=2**L-(-1)**L;
 const mat=b.slice(0,d).map((v,j)=>add(times(v,2),b[norm(-2*j,n)]));
 let test=[];
 for(let p=2;p<=H;p++){if(H%p||Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(i=>p%i===0))continue;
  const lost=d-rank(mat,p);if(lost!==d/L)throw Error('rank');test.push([p,lost]);
 }
 return {n,L,H,test};
}
const ranks=[3,5,15,17,51,85,255].map(spectrum);
const n=15, b=basis(n),D=b[0].length,Z=Array(D).fill(0), shifts=new Map();
for(let m=0;m<1<<n;m++){
 const A=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
 const supports=Array.from({length:n},(_,t)=>A.reduce((s,i)=>add(s,b[(i+t)%n]),Z).join());
 const rep=supports.reduce((s,t)=>s<t?s:t);
 let B=Z;
 for(let i of A)for(let j of A)for(let k of A)B=add(B,b[norm(i+j-2*k,n)]);
 const k=B.join();
 if(shifts.has(k)&&shifts.get(k)!==rep)throw Error('different primitive translation class');
 shifts.set(k,rep);
}
console.log({ranks,packets:1<<n,cubicReadouts:shifts.size});
~~~
