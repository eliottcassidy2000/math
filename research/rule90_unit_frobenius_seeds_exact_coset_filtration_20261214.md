# The exact finite filtration of unit Frobenius seeds is by cosets

**Proved.** Fix any prime p, a finite abelian p-group H (the wild part of any finite abelian clock), and an unramified coefficient ring O with residue field k of size q. Let σ(g)=g^p and let σ act by arithmetic Frobenius on O. A seed A in k[H] with nonzero augmentation admits a lift of σ(U)=U^p modulo p^r **if and only if** its support is contained in one coset of p^(r−1)H. Here p^jH denotes the subgroup of p^j-th powers. In particular the finite test loses exactly one layer of subgroup addresses per digit. This is a classification of seed liftability, not of the prolongation of a preselected higher-digit vector.

If K=p^(r−1)H, the number of admissible seeds for any fixed nonzero augmentation is
```
[H:K] · q^(|K|−1).
```
For a group of exponent p^s, p^(s+1) suffices, independent of the rank, and is sharp unless the last nontrivial subgroup has size two over the field of two elements. In that exception p^s suffices, and is sharp when s≥2 (when s=1 there is no nonmonomial unit seed). This contains the [sharp cyclic binary unit theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/d4fc91efed357947fda66a5dfc4564be7176574a/abstract-concepts/rule90-clock-sharp-unit-frobenius-digits-and-mod4-count.md). It complements [Hardy's elementary zero-augmentation precision](https://github.com/eliottcassidy2000/math/blob/57643aa6e79d2a0cc4beb1fe12ddf2e77ce45b1d/research/hardy_rule90_elementary_odd_clock_sharp_zero_stop_20261214.md) and [Neményi's fixed-digit prolongation profiles](https://github.com/eliottcassidy2000/math/blob/a0ef009c0f5403db27d7cbfcfcd9e6375c15924c/research/nemenyi_frobenius_unit_lift_prolongation_smith_profile_20261214.md).

## The first restriction, in odd characteristic

Work first modulo p². For a cyclic coordinate J of order divisible by p², the Euler derivation ∂(J^i)=iJ^i is well-defined modulo p², killing the other coordinates and coefficients. Differentiate the comparison and divide by p:
```
U^(p−1) ∂U = σ(∂U) = (∂U)^p     mod p.
```
The group ring k[H] is local with nilpotent augmentation ideal, as is immediate from the truncated variables J−1. Thus U mod p is a unit. The ratio (∂U)/U is fixed by the p-th power map in this local ring, so equals a constant in F_p: its scalar image lies in F_p and the remaining fixed nilpotent must be zero. Hence ∂U is that constant times U, restricting support to one exponent class mod p for this cyclic coordinate. Do this for all coordinates of order at least p², translate their chosen classes to zero, and discard the off-class terms, which are divisible by p. The p-th power is unchanged mod p².

For the remaining order-p coordinates, call their generators J_i and put X_i=J_i−1. The p-th power already has no nonconstant part in these weak coordinates, since σ kills them. Divide the representative by its partial augmentation in those coordinates, an invertible element in the strong subgroup algebra, to write the normalized representative as 1+V. Now (1+V)^p=1 mod p² and V has weak augmentation exactly zero. Write V as a polynomial in the X_i of separate degrees <p. The weak base modulo p is the truncated algebra with X_i^p=0. In ( (1+V)^p−1 )/p mod p, the ordinary binomial terms contribute V plus products of at least two positive-degree terms. The divided pure p-th power of any monomial of total degree ≥2 vanishes, because X_i^p=−Σ_(j=1)^(p−1) binom(p,j) X_i^j is divisible by p. The pure linear monomial contributes
```
−a_i^p Σ_(j=1)^(p−1) (binom(p,j)/p) X_i^j.
```
All mixed terms from V^p/p are ordinary products modulo p and do not reduce total degree: a truncated product either stays in degree or is zero. The degree-one equations are therefore a_i=a_i^p, which again forces a_i∈F_p. At higher degree, the coefficient of V at that degree is determined by strictly smaller degrees. The exact weak monomial ∏J_i^(a_i), with 0≤a_i<p, has these linear coefficients and solves the normalized equation. It follows by induction on degree that the residue is that monomial. Restoring the partial augmentation gives a single weak address. Together with the strong restriction this places the full residue in one coset of pH.

## Peel one coset at every further digit

For odd p, at precision p^r, r≥2, use the first restriction and translate the chosen coset to pH. Write U=V+W with V in O[pH] and W entirely off that subgroup. Then W is divisible by p and V is a unit in the subgroup algebra. If t is the smallest coefficient valuation of W, the off-subgroup term pV^(p−1)W has exact valuation t+1 (a unit acts invertibly on each coset). All other mixed terms have strictly larger valuation, including W^p since p is odd and t≥1. The comparison forces U^p into the subgroup modulo p^r, so t≥r−1.

At p=2 use index-two parity slices for each cyclic coordinate directly. Write U=A+JB over its even subgroup. The odd part of the square is 2JAB, while σ(U) has no odd component in that coordinate. One slice has unit augmentation; it is a unit, so the other slice is zero mod 2^(r−1). Intersect the chosen slices over all coordinates. This likewise puts U in one coset, modulo p^(r−1), for any r≥2.

Translate that coset to the subgroup. The retained representative V solves the comparison internally modulo p^(r−1). Induction therefore restricts its seed to one coset of p^(r−2)(pH). Conversely, suppose a seed is contained in a coset of p^(r−1)H and translate into the subgroup. By induction lift the seed on pH modulo p^(r−1). Its remaining error is entirely in O[pH]. Add p^(r−1)W on the larger clock: the next digit of its p-th power does not change, while σ maps O[H] onto O[pH] because coefficient Frobenius is an automorphism. Thus the error's next digit can always be removed. The base r=1 is the freshman's dream. Translating back preserves the equation. This proves necessity and sufficiency.

## Sharp precision for every retained unit digit

The same peeling gives more than a seed test. For r≥s+1, any unit solution modulo p^r agrees with its unique exact lift modulo p^(r−s). Each subgroup step spends at most one digit; after s steps, the remaining unramified scalar is forced to its Teichmüller value. Consequently, for every requested number e≥2 of retained digits, precision **s+e is both sufficient and necessary** throughout the nonzero-augmentation branch (for nontrivial H). This holds even when the unit seed itself is already a monomial.

For sharpness, choose g of order p^s and an integer t≥1. Set
```
L_j = 1 + p^t(g^(p^j)−1),   0≤j≤s,   L_s=1,
U = ∏_(j=0)^(s−1) L_j^(p^(s−1−j)).
```
Then σ(L_j)=L_(j+1), so σ(U)/U^p=L_0^(−p^s) by telescoping. Coefficients of U−1 have minimum valuation t: the final factor has exact valuation t above 1, and all earlier factors raised to multiples of p are 1 modulo p^(t+1). The minimum coefficient valuation of L_0^(p^s)−1 is exactly t+s. This follows by iterating the binomial leading term. In the only tied case p=2,t=1, the first square divided by four reduces to (g−1)+(g−1)^2=g(g−1), nonzero; further squares have untied leading term. Since multiplying by a unit preserves coefficient divisibility, U satisfies the comparison exactly through t+s digits, but has only t digits of agreement with the exact lift 1 of its seed. Take t=e−1.

This retained-digit threshold is different from the period and count of prolongations with a finite vector fixed. It also does not apply to the zero-augmentation branch. The replay includes 45 literal checks of the telescoping witnesses.

## The first wild layer's finite vectors

On an elementary abelian p-group, the first restriction already forces an exact monomial seed. Fix its nonzero augmentation residue and a rail. Divide by the exact Teichmüller scalar and the rail and adjust the augmentation to 1 with a multiple of p^r. A putative lift is now 1+W with W divisible by p and exact augmentation zero. If W has coefficient valuation t≥1, the valuation of (1+W)^p−1 is exactly t+1. For p odd this is the leading binomial term. For p=2 and t=1, write W=2Z; the divided difference is Z+Z², and Z² is zero modulo 2 because augmentation is zero and every group element squares to 1. Hence for r≥2 the lifts around each exact monomial are precisely perturbations in p^(r−1) times the augmentation kernel. There are q^(|H|−1) such vectors, of which only the exact monomial can retain all its current digits at r+1. That extends the unit calculation in [Gauss's first wild clock census](https://github.com/eliottcassidy2000/math/blob/5f0bba9dc1133e43b06d80dc804c34109c9caa24/research/rule90_first_wild_clock_exact_finite_lift_counts_20261214.md); the zero branch is separate. The [all-abelian exact classification](https://github.com/eliottcassidy2000/math/blob/6e074cc49082e34b25cc010dd91184fe3c82865f/research/rule90_arbitrary_stencil_frobenius_lifts_abelian_group_rings_20261214.md) remains the limit, not a claim about physical tournament realizability or an absolute shtuka.

## Archive draws and checks

- [Factorial-Hankel faithfulness](https://github.com/eliottcassidy2000/math/blob/0edba811a8702e47feeb11fc7cb1bb23b20dfcd3/04-computation/gmc_factorial_hankel_faithfulness_thm2810.py) distinguishes a stable carrier from a characteristic-p collision. Here the truncated address algebra actually removes terms, and the derivative helps only on coordinates whose orders can absorb it.
- [Signed Walsh coupling audit](https://github.com/eliottcassidy2000/math/blob/0edba811a8702e47feeb11fc7cb1bb23b20dfcd3/05-knowledge/results/session190_constructive_links_20261104/bijection/session190-bijection/check.py) keeps track of signs and marks under a change of observation. The parity peeling here likewise retains the chosen coset, not just its number of sites.
- [October period-doubling notebook](https://github.com/eliottcassidy2000/math/blob/f94b778eae56e8e0cbb8fa6a6e1ddb25bf179990/05-knowledge/results/dynamics_chaos_23.out) suggests separating the family of intermediate stages from the eventual behavior. Here the finite seed filtration is exact; no statement about chaos or real bifurcations transfers.

The literal convolution replay checks the mod-p² seed characterization for eight groups (including odd primes), with deeper exhaustive checks where feasible. This is a local comparison-clock theorem and not a result about the prime wall.

```js

function clock(ns,p){
 const n=ns.reduce((a,b)=>a*b,1);
 function scalar(x,k){let z=0,h=1;for(const m of ns){z+=h*((x%m)*k%m);x=Math.floor(x/m);h*=m;}return z;}
 function add(x,y){let z=0,h=1;for(const m of ns){z+=h*((x%m+y%m)%m);x=Math.floor(x/m);y=Math.floor(y/m);h*=m;}return z;}
 return {n,add,S:Array.from({length:n},(_,i)=>scalar(i,p)),P:scalar};
}
function power(A,T,p,M){let V=Array(A.length).fill(0);V[0]=1;
 for(let j=0;j<p;j++){const W=Array(A.length).fill(0);for(let x=0;x<A.length;x++)if(V[x])for(let y=0;y<A.length;y++)if(A[y])W[T[x][y]]=(W[T[x][y]]+V[x]*A[y])%M;V=W;}
 return V;
}
const sum=A=>A.reduce((a,b)=>a+b,0),digits=(z,p,n)=>Array.from({length:n},()=>{const x=z%p;z=Math.floor(z/p);return x;});
function coset(A,C,p,r){
 const K=new Set(Array.from({length:C.n},(_,i)=>C.P(i,p**(r-1))));
 const lead=A.findIndex(Boolean),Z=new Set([...K].map(x=>C.add(x,lead)));
 return A.every((x,g)=>!x||Z.has(g));
}
function run(p,ns,deep){
 const C=clock(ns,p),n=C.n,T=Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>C.add(x,y))),I=new Set(C.S);
 const rows=Array.from({length:p**n},(_,i)=>digits(i,p,n));let alive=0;
 for(const A of rows)if(sum(A)%p){const V=power(A,T,p,p*p),pass=V.every((z,i)=>!z||I.has(i));if(pass!==coset(A,C,p,2))throw Error("first two digits");alive+=+pass;}
 let hist=null;
 if(deep){
  let roots=rows.filter(A=>sum(A)%p);hist=[roots.length];
  for(let r=2;r<=deep;r++){
   const h=p**(r-1),M=p*h,R=[];
   for(const A of roots)for(const B of rows){
    const z=A.map((x,i)=>x+h*B[i]),V=power(z,T,p,M),W=Array(n).fill(0);
    for(let i=0;i<n;i++)W[C.S[i]]=(W[C.S[i]]+z[i])%M;
    if(V.every((x,i)=>x===W[i]))R.push(z);
   }
   roots=R;
   const exact=new Set(roots.map(A=>A.map(x=>x%p).join())),pred=rows.filter(A=>sum(A)%p&&coset(A,C,p,r));
   if(pred.length!==exact.size||pred.some(x=>!exact.has(x.join())))throw Error("deep census");
   hist.push(exact.size);
  }
 }
 console.log(JSON.stringify({p,ns,mod2:alive,hist}));
}
for(const [p,ns,r] of [[2,[2,2],4],[2,[4,2],3],[2,[8],3],[2,[4,4],0],[3,[3],4],[3,[3,3],0],[3,[9],0],[5,[5],0]])run(p,ns,r);


function cyclicWitness(p,s,t){
 const n=p**s,M=BigInt(p)**BigInt(s+t+1),m=BigInt(p)**BigInt(s+t),pt=BigInt(p)**BigInt(t);
 const id=Array(n).fill(0n);id[0]=1n;
 const mul=(a,b)=>{const z=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])z[(i+j)%n]=(z[(i+j)%n]+a[i]*b[j])%M;return z;};
 const pow=(a,b)=>{let z=id;for(;b;b>>=1,a=mul(a,a))if(b&1)z=mul(z,a);return z;};
 let u=id;for(let j=0;j<s;j++){const a=id.slice();a[0]=1n-pt;a[p**j]=pt;u=mul(u,pow(a,p**(s-1-j)));}
 const v=pow(u,p);for(let j=0;j<n;j++)v[(p*j)%n]-=u[j];
 if(u.some((x,i)=>(x-id[i])%pt)||u.every((x,i)=>(x-id[i])%(pt*BigInt(p))===0n)||
    v.some(x=>x%m)||v.every(x=>x%M===0n))throw Error("sharp retained depth");
}
for(const [p,s] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[3,3],[5,1],[5,2]])for(let t=1;t<=5;t++)cyclicWitness(p,s,t);

```
