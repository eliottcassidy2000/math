# Cayley separation locates the first full square-root determinant resonance

**PROVED for a common square-root branch (and separable row/column signs).**
[Heraclitus's bordered result](heraclitus_full_root_determinant_odd_prime_no_border_resonance_20261211.md)
has no prime-sized resonance. In fact, if the two axes are fixed modulo
p^a and p^b, respectively, put s=a+b (a,b>=1 for odd p; a,b>=3 at 2).
The first size of a full root matrix with a genuine valuation resonance is

    B = p^s        for p>=5,
        3^(s+1)    for p=3,
        2^(s−1)    for p=2.

So at the minimum branch depths it first occurs at 25 nodes at 5,
27 nodes at 3, and 32 nodes at 2. [Gauss independently obtained the
odd-prime threshold and lifting law](gauss_first_bordered_root_determinant_resonance_20261211.md);
the dyadic threshold, mod-p² formula and scaled Newton Smith list are
additional here. At all smaller sizes, and at size B+1,
the valuation is the spatial Vandermonde valuation plus the sum of the
leading binomial-coefficient valuations. At size B there is one tied
term, and its resonance is a smooth lifting disk. The same calculation
gives the complete Smith list in the **scaled Cayley–Newton matrix**,
not the Smith list of the raw integer root matrix.

## Separate the axes before taking derivatives

Write R=x_0+y_0, a square unit, X_i=(x_i−x_0)/(R+x_i−x_0),
Y_j=(y_j−y_0)/(R+y_j−y_0). The fractional-linear changes are isometries
on the appropriate scaled coordinate balls (up to multiplication by
their unit derivatives). Each original spatial Vandermonde differs
from the corresponding transformed Vandermonde by a unit. After
dividing by square-root row and column units and by the common root
factor, the full root entry is exactly

    sqrt(1−X_i Y_j).

Indeed (1+x)(1+y)(1−xy/[(1+x)(1+y)])=1+x+y, with original offsets divided
by R. The identity uses the same local branch on both sides: at odd p
these normalized roots are 1 mod p; at 2 both axes begin in 8Z_2 and
they are 1 mod 4. Flipping whole rows or columns changes none of the
charges. Nonseparable signs do not fall under the proof.

Put A_i=X_i/p^a, D_j=Y_j/p^b, and c_l=(-1)^l binom(1/2,l).
Then the kernel is the sum of **diagonal** monomials
d_l A_i^l D_j^l, d_l=p^(s l)c_l. In Cauchy–Binet there is only
one chosen index tuple, shared by both axes. The quotient of each
spatial alternant by its Vandermonde is an integral Schur polynomial;
for consecutive indices 0,...,k it is 1, and replacing just k by k+1
gives the sum of the scaled nodes. Valuations are thus governed by

    w(l)=v_p(d_l),   w(l)-w(l−1)=s+v_p(2l−3)−v_p(2l),  l>=1.

For odd p>=5 this increment is strictly positive before p^s and zero
there. At p=3 a denominator 3 contributes at least one matching digit
in the numerator, so strict positivity holds before 3^(s+1), with
zero increment there. At either odd prime, c_B is a unit: up to a
power of 2, c_B is Catalan(B−1). Adding B−1 to itself has exactly
v_p(B) carries in base p, canceled by dividing that binomial
coefficient by B. Since every c_l is p-integral, all l>B give
w(l)>=s l>w(B). At p=2, v_2(c_l)=popcount(l)−2l for l>=1
by the odd-double-factorial formula. This gives the same conclusions
with B=2^(s−1), since w(B)=(s−2)B+1 and no later l can fall back
to this weight.

## The exact charge and the isolated tie

For a matrix of k+1 nodes per axis define the principal excess
E_k=sum_(l=0)^k v_p(c_l). Up to size B+1, away from k=B−1, the
consecutive tuple is uniquely lowest in the normalized determinant
and the exact excess is E_k. This extends the earlier range k<=p.
For k=B−1 define F to be the determinant of the transformed kernel
divided by V_A V_D prod_(l=0)^k d_l. Its power series in the scaled
nodes has integral coefficients tending to zero with degree.
All nonprincipal tuples except the single exchange B−1→B cost
at least two more digits: the preceding weight jump is at least two,
and the following weights exceed the tied weight by at least two
(s>=2 odd p, s>=6 at p=2). Thus exactly modulo p^2,

    F = 1 + C (sum_i A_i)(sum_j D_j),
    C = p^s(2B−3)/(2B)
      = −3/2 mod p^2  for p>=5,
        −1/2 mod 9    for p=3,
         1 mod 4      for p=2.

The excess is E_k+v_p(F). Vary one A-coordinate with the others fixed
and with sum D a unit. The linear coefficient of F mod p is a unit
and all higher coefficients are multiples of p. Every difference
quotient therefore has the same unit reduction; the function is a
bijective isometry Z_p→Z_p. In the unique resonant first residue it
lifts each further digit uniquely. If sum D is not a unit there is
no resonance. Distinct nodes can be chosen in any prescribed pattern
of first residues. Under independent Haar scaled nodes (with the base
coordinate 0 on both sides), the resonance probability is (p−1)/p^2,
and conditional on it the extra valuations beyond the first are
geometric with tail p^(−j). This is not a density of integral grids.

## A full Newton Smith list at the same threshold

Apply divided differences in the **scaled variables** A and D to
the unit-normalized full kernel. Its matrix is
N_A diag(d_l) N_D^T with (N_A)_(i,l)=h_(l−i)(A_0,...,A_i) for l>=i
and zero otherwise, and similarly for D. The truncation of each N
to columns 0,...,k is unit upper triangular. After integral basis
changes the leading part is diag(d_0,...,d_k), and the tail is divisible
entrywise by the least future w(l). When this is strictly greater
than w(k), all Smith exponents are exactly w(0),...,w(k):
factor the diagonal row powers and reduce modulo p. At the tie,
the tail is still divisible by p^w(k), strictly higher than every
previous diagonal exponent. Eliminate the previous pivots; they stay
fixed, and the last Smith exponent is exactly w(k)+v_p(F), allowing
infinity. No Smith assertion is made before the coordinate,
normalization, and divided-difference operations.

## Archive and reproduction

The [July Cayley staircase reflection](../../07-reflections/two-geometries-one-algebra-the-cayley-transform-bridges-the-staircase-and-the-circle-opus-20260701.md)
suggested first changing coordinates to split a shared operation. Here
the literal transfer is the scalar fractional-linear identity on the
two axes, not the tournament spectrum. The
[binomial formula at Eq. 4.6.7](https://dlmf.nist.gov/4.6.E7) is the
classical entry expansion; [Krattenthaler, §2.1 p. 6](https://www.mat.univie.ac.at/~kratt/akkomb/detsurv.pdf#page=6)
identifies the generalized alternant quotient. The comparison with
[the anchored mod-five resonance](ramanujan_erdos885_five_adic_second_digit_and_resonance_lift_20261211.md)
is exact: before bordering there are two independently chosen Taylor
tuples, and the second elementary symmetric sum can survive mod 25;
this diagonal representation of the full kernel has only one tuple,
so the first resonance is later and simpler.

The replay forms the scaled Newton matrices mod p^2 after dividing
row i by its leading d_i, and checks 80 matrices at p=2,3,5,7,
with five resonances. It checks the normalized read directly, not a
census of actual positive integer square-root grids.

```js
console.log((()=>{
const mod=(x,M)=>(x%M+M)%M;
function vp(x,p){let r=0;if(!x)return Infinity;while(x%p===0n){x/=p;r++;}return r;}
function inv(a,M){for(let n=1n;n<M;n++)if(mod(a*n,M)===1n)return n;throw Error("unit");}
function det(A,p,M){A=A.map(r=>r.slice());let z=1n;for(let i=0;i<A.length;i++){
 let best=Infinity,j=-1;for(let t=i;t<A.length;t++){let v=vp(A[t][i],p);if(v<best){best=v;j=t;}}
 if(j<0)return 0n;
 if(i!==j){[A[i],A[j]]=[A[j],A[i]];z=-z;}
 const u=A[i][i],d=p**BigInt(best),iv=inv(u/d,M);z=mod(z*u,M);
 for(let t=i+1;t<A.length;t++){let f=mod((A[t][i]/d)*iv,M);
  for(let s=i+1;s<A.length;s++)A[t][s]=mod(A[t][s]-f*A[i][s],M);}
}return mod(z,M);}
function weights(p,s,n,M){
 let w=[0],u=[1n];
 for(let r=1;r<=n;r++){let a=BigInt(2*r-3),b=BigInt(2*r);let x=vp(a,p),y=vp(b,p);
  w.push(w[r-1]+s+x-y);u.push(mod(u[r-1]*(a/p**BigInt(x))*inv(b/p**BigInt(y),M),M));}
 return [w,u];
}
function H(xs,n,M){let R=[1n,...Array(n).fill(0n)],out=[];
 for(const x of xs){for(let r=1;r<=n;r++)R[r]=mod(R[r]+x*R[r-1],M);out.push(R.slice());}
 return out;}
let seed=12345;
const rand=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n;};
const sum=X=>X.reduce((a,b)=>a+b,0n);
let count=0,hits=0;
for(const [P,s,B] of [[2,6,32],[3,2,27],[5,2,25],[7,2,49]]){
 const p=BigInt(P),M=p*p;
 const [w,u]=weights(p,s,B+6,M);
 if(w[B]!==w[B-1]||w.slice(1,B).some((x,i)=>x<=w[i]))throw Error("weights");
 const C=P===2?1n:mod((P===3?-1n:-3n)*inv(2n,M),M);
 for(const k of [3,B-2,B-1,B])for(let v=0;v<5;v++){
  const A=[0n,...Array.from({length:k},(_,i)=>BigInt(50*(i+1)+rand(45)+1))],
        D=[0n,...Array.from({length:k},(_,i)=>BigInt(70*(i+1)+rand(69)+1))];
  if(k===B-1&&v===0){A[k]+=mod(1n-sum(A),p);D[k]+=mod(-inv(C,p)-sum(D),p);}
  const HA=H(A,B+5,M),HD=H(D,B+5,M);
  const N=A.map((_,i)=>D.map((_,j)=>{let z=0n;for(let r=Math.max(i,j);r<=B+5;r++){
    const e=w[r]-w[i];if(e<0)throw Error("ordering");
    if(e<2)z+=p**BigInt(e)*u[r]*inv(u[i],M)*HA[i][r-i]*HD[j][r-j];
  }return mod(z,M);}));
  const actual=det(N,p,M), want=k===B-1?mod(1n+C*sum(A)*sum(D),M):1n;
  if(k===B-1?actual!==want:actual%p!==1n)
    throw Error([P,k,actual,want].join(","));
  if(k===B-1&&actual%p===0n)hits++;count++;
 }
}
return {count,hits};
})());
```
