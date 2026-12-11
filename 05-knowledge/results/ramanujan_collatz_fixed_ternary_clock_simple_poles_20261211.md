# The fixed-digit ordinary Collatz clock has a periodic, sharp transient

**PROVED, fixed h, ordinary clock on the odd-root Haar average weighted
by unit predecessor count.** In the [reverse-address cutoff](ramanujan_collatz_ordinary_clock_ternary_address_cutoff_20261211.md)
the digit bound for fixed h had a polynomial factor n^(h−1).
In fact, with a=(sqrt(21)−3)/2 and b=1−a, the exact signed profile
on the units mod 3^h obeys, for n>=h−1,

    mu_(n,h)−nu_h = [a^n R_h(n)+(-b)^n E_h]/u_n,
    u_n=(1−(-b)^(n+1))/(1+b),

where E_h is fixed and R_h is a rational-vector periodic function
with period dividing 2·3^(h−1). In particular the sharp total variation
rate is **Theta_h(a^n)**, without a polynomial, with a nonzero periodic
leading vector. At h=1 the leading TV constant is exactly (1+b)/10.
The exact minimal vector period is **finite-exact through h=8**;
this note does not claim it for all h. No statement is made about the
growing-digit cutoff, unweighted integer orbits, or Collatz convergence.

## The small pole calculation

Write G_h=(Z/3^h)^×. Let U_{n,h} be the unnormalized law of the root
formed by assigning each ordinary D/O word the Haar weight 3^(-#O),
with D(x)=x/2, O(x)=(3x+1)/2, and costs 1 and 2. The initial measure
U_{0,h} is Haar on G_h. For n>=1,

    U_(n,h)=D_* U_(n−1,h) + (1/3) O_* U_(n−2,h),

with the negative-time term zero. Its total mass is
Z_n=a^(-n) u_n, whose generating function is
Z(z)=1/(1−z−z²/3). This exact recurrence concerns the ordinary
clock, not the shortcut clock with both terms of cost one.

Use **multiplicative** characters of G_h here. For a character chi
of exact conductor 3^j, j>=1, D multiplies its moment by
lambda_chi=chi(2^(-1)), whereas chi(O(x)) factors through G_(j−1)
(for j=1 it is constant). Thus the moment generating function
f_chi(z) satisfies

    (1−z lambda_chi) f_chi(z)
       = (z²/3) sum_psi c_(chi,psi) f_psi(z),

where the finitely many psi on the right have lower conductor and the
c's are the Fourier coefficients of chi composed with O. There is no
initial term: Haar annihilates nontrivial characters.

Now 2 generates G_h (v_3(2^(2·3^t)−1)=t+1), so distinct characters
have distinct lambda, and a character of exact conductor 3^j
cannot have the same lambda as a lower-conductor character. By induction
on j the only poles besides the two simple poles of Z(z) are **simple**
root-of-unity poles. This is the decisive no-resonance point: a crude
count of j levels permits repeated factors, but the actual diagonal
labels cannot repeat. The polynomial part of f_chi has degree at most
j−2 because each recursion increases the growth at infinity by at
most one, starting with O(z^-2) for Z(z). For n>=h−1 no polynomial
part contributes. Fourier inversion gives the same pole set and
transient bound in ordinary residue coordinates.

## Normalize and certify sharpness

The coefficient of a^(-n) is nu_h/(1+b), by the established
stationary limit of the normalized law (or by taking the residue in
the recurrence). The other real pole gives a constant vector times
(-b/a)^n. The simple root-of-unity poles give a vector R_h(n) periodic
with period dividing |G_h|, with zero total mass. It is rational:
in residue coordinates the rational generating function has a
unique rational partial fraction split between the relatively prime
mass quadratic and the cyclotomic factors, and the coefficient
sequence of the cyclotomic part is rational. Subtract Z_n nu_h
and divide by Z_n to obtain the displayed formula.

The projection onto the first digit proves sharpness for all n.
The unnormalized mass difference between residues 2 and 1 has
generating function

    z²/[3(1+z)(1−z−z²/3)].

The pole at -1 contributes exactly (-1)^n/5 to that difference.
Hence R_h(n) has first-digit contrast (-1)^n/5 for every n
by projection, and its TV norm is at least 1/10. The (-b)^n term
is smaller than a^n. This proves the sharp fixed-h rate even without
knowing which higher Fourier poles actually survive. After multiplication
by a^(-n), the first-digit TV converges to (1+b)/10, while at higher
h the statement is a finite periodic asymptotic, not a claim of a
single constant.

## Finite replay of the actual period

To check exact minimal period without approximating Fourier amplitudes,
apply to the unnormalized vector the operator
U_(n+2)−U_(n+1)−U_n/3. It kills the mass quadratic and acts on each
root-of-unity Fourier frequency by a nonzero scalar, so the result
has the same minimal period as R_h after the finite polynomial
transient. Scaling the initial vector to 1 on every unit and reducing
modulo 101 cannot produce a false witness of a missing period.
The only maximal proper divisors of L_h=2·3^(h−1) are L_h/2 and
(if h>1) L_h/3. For each h<=8 the single residue coordinate 1 at
n=h+2 already gives both required mismatches. This finite result is
separate from the abstract pole bound at arbitrary h.

[S70](../../00-navigation/S70.md) distinguishes full reconstruction
from lower moments; here a lower-conductor projection deletes exact
periods. [S142](../../00-navigation/S142.md) warns that a weighted
response need not solve the Boolean source problem; this is a
predecessor-weighted law on root classes. [S241](../../00-navigation/S241.md)
likewise separates faithful arithmetic reads from arbitrary target
coverage. The original [Tao paper, §§1.3–1.5](https://arxiv.org/pdf/1909.03562)
relates first-passage stabilization to high **additive** Fourier
frequencies of a different Syracuse random walk. The conductor-lowering
multiplicative recursion here is for the fixed ordinary clock and does
not invoke that theorem. Compare also [Wirsching's normalized
3-adic precursor counts, §§1–2](https://www.math.uni-bielefeld.de/baake/algdyn/posden.pdf).

```js
console.log((()=>{
function verify(h,P=101){
 const M=3**h,L=2*M/3,D=(M+1)/2,inv3=34,n=h+2;
 const p=h===1?[2]:[2,3],indices=[n,...p.map(q=>n+L/q),n+L];
 const at=new Map(),max=n+L+2;let x=new Uint16Array(M),y;
 for(let i=1;i<M;i++)if(i%3)x[i]=1;
 if(indices.some(i=>i===0))at.set(0,x[1]);
 const wanted=new Set(indices.flatMap(i=>[i,i+1,i+2]));
 for(let t=1;t<=max;t++){
  const z=new Uint16Array(M);
  for(let i=1;i<M;i++)if(i%3){
   const j=i*D%M;z[j]=(z[j]+x[i])%P;
   if(t>=2){const k=(3*i+1)*D%M;z[k]=(z[k]+inv3*y[i])%P;}
  }
  if(wanted.has(t))at.set(t,z[1]);y=x;x=z;
 }
 const G=t=>((at.get(t+2)-at.get(t+1)-inv3*at.get(t))%P+P)%P;
 if(G(n)!==G(n+L))throw Error("expected period");
 for(const q of p)if(G(n)===G(n+L/q))throw Error("need second witness");
 return [h,L,G(n),...p.map(q=>G(n+L/q))];
}
return Array.from({length:8},(_,i)=>verify(i+1));
})());
```
