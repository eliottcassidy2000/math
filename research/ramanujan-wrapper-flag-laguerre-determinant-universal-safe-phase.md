# Flag-matrix singular primes are Laguerre zeros; one safe diagonal phase is universal

The even nested tournament path-slot compiler has flag F(q)→q²F(q)+q[F(q+1)−F(q−1)] on even polynomials with F(0)=0. At an odd prime p use the h=(p−1)/2 evaluations at q=1,...,h. Let D=diag(1²,...,h²), and deform the flag by a scalar lambda:
    T_lambda F(q)=q²F(q)+lambda q[F(q+1)−F(q−1)].
The previous [singular-prime 23 stable-image control](https://github.com/eliottcassidy2000/each-problem/commit/0829f72d7904dd732cf9f9be7da741d7c8242683) is a special case lambda=1. This note supplies a scalar classification and a uniform safe macro at every zero. It does not certify full controllability of the old-clock kernel at every new prime.

**Theorems.** In F_p[lambda],
```
det T_lambda = (h!)² L_h(-4lambda)
             = (-1)^(h+1) L_h(-4lambda).
```
Here L_h is the ordinary Laguerre polynomial L_h(x)=sum_{j=0}^h binom(h,j)(-x)^j/j! ([NIST DLMF 18.5.12, alpha=0](https://dlmf.nist.gov/18.5.E12)). Thus singularity of the standard flag is exactly the vanishing of L_h(-4) modulo p. The determinant has only simple roots over the algebraic closure, none at zero. At any singular lambda∈F_p, rank is h−1 and the actual macro T_lambda D^(-1) maps im T_lambda **invertibly onto itself**, even if T_lambda has a nontrivial nilpotent zero block. Every-phase stable compression is a separate statement.

Exact scan: p≤100,000, 9,591 odd primes, checked independent continuant determinant and truncated Laguerre sum. **Only 23 singular** in this range. This is a finite check, not a proof of uniqueness over all primes.

## 1. Solve the full signed difference equation by a group-ring gauge
View a vector f on residues q∈F_p as G_f(t)=sum_{q=0}^{p−1} f(q)t^q in A=F_p[t]/(t^p-1), equivalently F_p[z]/z^p with z=t−1. The derivative is well-defined on the quotient in characteristic p. The function operator
    f(q)→q f(q)+lambda(f(q+1)−f(q−1))
is exactly L_lambda=t d/dt+lambda(t^-1−t) on A. The group-ring gauge
    G_lambda(t)=sum_{j=0}^h lambda^j (t+t^-1−2)^j/j!
is invertible (its value at t=1 is 1). Write X=t+t^-1−2=(t−1)²/t. Then X has z-valuation2 and X'=1−t^-2 has valuation at least1. Differentiating the truncated exponential gives G'_lambda=lambda(1−t^-2)G_lambda exactly, since the omitted remainder lambda^(h+1) X'X^h/h! has valuation at least 2h+1=p. So
    L_lambda(G_lambda H)=G_lambda t H'.
In particular the full operator is conjugate to the Euler operator, with simple spectrum all residues 0,...,p−1 and a one-dimensional kernel spanned by G_lambda. This is an exact finite characteristic-p exponential, not an analytic infinite series or a numeric eigenvalue inference.

Under reflection t→t^-1 the gauge is invariant; its coefficient function is even. The even-to-odd block of L_lambda has h rows and h+1 columns (coordinates f(0),...,f(h)), rank h. The kernel vector g_j=[t^j]G_lambda has
    g_0=sum_{j=0}^h (-lambda)^j binom(2j,j)/j!,
    g_h=lambda^h/h!.
Indeed the supports lie in [-h,h], so no nonzero exponent can wrap to residue0; only the j=h summand has t^h. Since h≡−1/2 modp, binom(2j,j)=(-4)^j binom(h,j) modp. Therefore g_0=L_h(-4lambda).

The h×h block B_lambda obtained by imposing f(0)=0 has diagonal 1,...,h−1,h+lambda, upper lambda, lower −lambda. T_lambda=diag(1,...,h)B_lambda. For lambda≠0, cofactor kernel of the rectangular block is proportional to g. Deleting the last column of the rectangular block leaves upper triangular matrix with diagonal −lambda, so its signed cofactor at index h is lambda^h. Hence the proportionality constant is h!, and the cofactor at index0 is det B_lambda=h!g_0. Multiply by h! for T_lambda. This extends to lambda=0 by polynomial identity (or direct diagonal computation) and Wilson's theorem gives (h!)²=(-1)^(h+1). The same cofactor proves rank≥h−1 directly.

## 2. Universal simple crossing and one safe blank phase

L_h(x) satisfies the elementary coefficient recurrence giving xL''+(1−x)L'+hL=0. A repeated root x0≠0 would force its second derivative to vanish, and differentiation inductively forces every derivative through degree h to vanish at x0. Since h<p, all factorials are units, contradictory to L_h being nonzero. At zero L_h(0)=1. The determinant polynomial therefore has only simple nonzero roots.

At a singular lambda let k and ell be nonzero right and left kernel vectors (each line one-dimensional). Simplicity of the determinant means its derivative is nonzero; the adjugate has rank one, proportional to k ell^T. Thus
    ell^T T'_lambda k != 0.
But T_lambda k=0 and T_lambda=D+lambda T'_lambda, so
    ell^T D k = -lambda ell^T T'_lambda k !=0.
This is the key safe-phase theorem. S=im T_lambda=ker ell^T, kernel of T_lambda D^-1 is span(Dk), disjoint from S. Therefore T_lambda D^-1 restricted to S is a linear isomorphism S→S and has rank h−1 even after arbitrary iteration. D^-1 is an actual positive blank power because D has order h for h>1. From an arbitrary nonzero entrant v, some blank phase avoids ker T_lambda: otherwise v and Dv both lie in ker, which would make k an eigenvector of the diagonal D with distinct entries. Such an eigenvector is a coordinate axis; no column of T_lambda vanishes for lambda≠0 (and the h=1 case checked directly has T_lambda singular zero, S=0). For p=3, lambda=1 standard flag is invertible; at the deformed zero lambda=2 the stable bank has dimension zero, so only the rank statement, not nonzero-entry, applies. For h>=2 this proves a nonzero entrant can be moved into S, then the safe macro iterated.

Caution: an allowed phase satisfying an external clock's congruences need not coincide with D^-1. The result guarantees existence of a local safe phase, not simultaneous preservation of unrelated old registers or full vector controllability.

## 3. Scalar stable compression and multiplicative Fourier read

For lambda≠0 the right kernel at a singular root is explicitly normalized by k_0=0,k_1=1,
    k_(j+1)=k_(j-1)−j k_j/lambda,
with final equation −lambda k_(h-1)+(h+lambda)k_h=0. The left kernel of T_lambda has
    ell_j = (−1)^(j-1) k_j/j
because alternating diagonal signs conjugate the tridiagonal B_lambda to its transpose, and the row scale is j. If ell^T k≠0 then T_lambda itself has stable image S and the projector P=I−k ell^T/(ell^T k). In this case
    P D^r | S invertible iff ell^T D^(-r) k != 0.
Indeed its kernel consists of v∈S with D^r v in span(k). Thus every-phase stable compression is read from a scalar signed multiplicative Fourier array
    W_r=sum_{j=1}^h (−1)^(j-1) k_j² j^(-2r-1),  r=0,...,h-1.
The rank(T²)=rank T criterion is W_0≠0; all r safe iff every W_r≠0. The universal safe phase r=-1 is exactly the nonvanishing proved by the simple root argument.

At the actual singular prime 23, lambda=1, the exact W array is
    12,22,9,13,3,18,7,11,5,5,21
in F23. All phases safe, independently confirming the earlier full-matrix entrant audit. This does not say the array is always nonzero at all deformed roots. For example deformations p=11,lambda=5; p=37,lambda=8; p=41,lambda=9 have stable T but respectively r=2,4,8 zero. At p=7,lambda=6; p=13,lambda=8; p=61,lambda=42, W_0 is zero, but the universal T_lambda D^-1 still has stable rank h−1. The distinction between zero eigenvalue multiplicity and singular rank is essential.

## 4. Exact finite replay

Standard lambda=1, every odd prime <=100,000: 9,591 independent determinant comparisons, singular list [23]. Compute k recurrence and the product of row scales separately from summing the Laguerre coefficients; successive signed hypergeometric terms have ratio −2(2j−1)/j². 
```js
function detscan(limit){let sieve=new Uint8Array(limit+1),sing=[],checks=0;const mod=(x,p)=>((x%p)+p)%p;for(let p=2;p<=limit;p++)if(!sieve[p]){for(let j=p*p;j<=limit;j+=p)sieve[j]=1;if(p<3)continue;let h=(p-1)/2,a=0,b=1,fac=1,term=1,S=1,iv=new Int32Array(h+1);iv[1]=1;for(let j=1;j<=h;j++){if(j>1)iv[j]=mod(-Math.floor(p/j)*iv[p%j],p);term=mod(mod(mod(-term*2,p)*(2*j-1),p)*iv[j],p)*iv[j]%p;S=(S+term)%p;fac=fac*j%p;if(j<h)[a,b]=[b,mod(a-j*b,p)]}let detB=mod((h+1)*b-a,p)*(h%2?1:-1); // this sign tentative: direct B continuant cross-check below
 let g=mod((h+1)*b-a,p); // signed k recurrence with k_h=b, detB=(-1)^(h-1)*g
 let direct=mod((h%2?1:-1)*g*fac,p);
 let formula=mod((h%2?1:-1)*S,p);if(direct!==formula)throw Error(JSON.stringify({p,direct,formula,S,g,fac}));checks++;if(!S)sing.push(p)
}return {limit,checks,sing}}
```

At all 4,225 (p,lambda) combinations of odd p<=199, direct continuant determinant and the deformed Laguerre value agree. There are 47 singular pairs, of which 44 have stable T, and all 47 have ell^T D k nonzero. (All 47 have h>=2 apart from the single p=3 deformed zero if included; there the safe-rank statement is vacuous and the derivative pairing is still nonzero.) 
```js
function deform(limit){let sieve=new Uint8Array(limit+1),check=0,roots=0,stable=0,safe=0,maxroots=0;const mod=(x,p)=>((x%p)+p)%p;
for(let p=3;p<=limit;p+=2)if(!sieve[p]){for(let q=p*p;q<=limit;q+=p)sieve[q]=1;let h=(p-1)/2,iv=Array(h+1).fill(0);iv[1]=1;for(let j=2;j<=h;j++)iv[j]=mod(-Math.floor(p/j)*iv[p%j],p);let rs=0;
for(let l=0;l<p;l++){let d0=1,d1=1,fac=1,term=1,S=1;for(let j=1;j<=h;j++){let dj=mod((j+(j===h?l:0))*d1+l*l*d0*(j>1?1:0),p);[d0,d1]=[d1,dj];fac=fac*j%p;term=mod(mod(mod(-term*2*l,p)*(2*j-1),p)*iv[j],p)*iv[j]%p;S=(S+term)%p}if(fac*d1%p!==mod((h%2?1:-1)*S,p))throw Error('det');check++;if(S)continue;if(!l)throw Error('zero root');rs++;roots++;
 let k=Array(h+1).fill(0),v=0,w=0;k[1]=1;
 // independently compute inverse of lambda for the kernel recurrence
 let inv=1;while(inv*l%p!==1)inv++;k[0]=0;k[1]=1;for(let j=1;j<h;j++)k[j+1]=mod(k[j-1]-j*k[j]*inv,p);
 for(let j=1;j<=h;j++){v=mod(v+(j%2?1:-1)*k[j]*k[j]*iv[j],p);w=mod(w+(j%2?1:-1)*k[j]*k[j]*j,p)}if(!w)throw Error('unsafe');safe++;if(v)stable++;
}maxroots=Math.max(maxroots,rs)}
return {limit,check,roots,stable,safe,maxroots}}
```
The loop code compares literal integer modular values; no polynomial approximation or floating rank tolerance. The computation is supporting evidence for the proved determinant and safe-phase theorem, not an all-prime zero bound.

## Archive synthesis
- [The compressed joint 2,3,5,7 register](https://github.com/eliottcassidy2000/math/commit/353c993a673e8a35341ac97cf8031ff6cf2c1b2b) and [the 23 projected-blank power](https://github.com/eliottcassidy2000/each-problem/commit/0829f72d7904dd732cf9f9be7da741d7c8242683) motivate separating stable image from old-clock preserving control.
- [Long balanced Gilbreath runs have a Laguerre spectral ladder](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_long_balanced_runs_laguerre_spectral_ladder.md) involves real corner modes, while the determinant here is a finite field Laguerre value. The shared polynomial is exact but the operators, fields and conclusion differ.
- [GRH prime-knot Laguerre cutoff](https://github.com/eliottcassidy2000/math/blob/main/research/grh_prime_knot_laguerre_cutoff_corner_tail.md) uses actual generating coefficients, as here a gauge identifies the precise coefficient before imposing a boundary. This is not an analytic GRH estimate.
- [Hyper-Bessel Laguerre–Pólya boundary](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2023-gmc2-hyperbessel-boundary-laguerre-polya.md) keeps the distinction between characteristic zero root location and finite-field singularity. The relevant primary definition is [DLMF 18.5.12](https://dlmf.nist.gov/18.5.E12).

No uniform all-prime residue selector, uniqueness of singular prime23, absolute Hamilton coverage, or Gilbreath proof follows.