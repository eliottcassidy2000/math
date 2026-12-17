# The cyclic fixed-field Chebotarev comparison has an exact proper-power correction

**Scope.** Original Lean crosswalk plus an independent counting proof and a conditional error-budget refinement. This does not establish the abelian input, GRH, or a global absolute shtuka. [Reading-edition #1044](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/887b5cb2694040bd39ea1f517c659d9040475ce7) identifies the relevant reduction; the current reading-edition head checked here was `defdcca4accb2f9b3a6b4ef621253ca5b757e388`.

## What the original declarations count

Let L/K be finite Galois with group G, choose σ in G, set H=⟨σ⟩, E=L^H, n=|H|, z=|C_G(σ)|. Write c_σ(x) for the unramified count over K of conjugacy class [σ], with absolute norm ≤x. The original [M42177.w652832](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M42177.lean#L17-L74), [M84776.w115785](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M84776.lean#L45-L77) give Un=zc_σ by counting primes upstairs with the named σ and **contracted** norm cutoff over K. [M89709](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M89709.lean#L54-L120) injects that set into abelian primes of E counted at absolute norm ≤x. [M01047.w204453](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M01047.lean#L19-L55) gives a sufficient converse via rational-prime norms and the absolute different. [M50899.w875277](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L63-L140) pays for both exceptional sets using [M45155](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45155.lean#L14-L139), and then symmetrizes the remaining transfer error.

Denote the abelian count by A_σ. Write A_σ^ur for the same count but retaining only primes of E above primes unramified in L/K. On that unramified part there is an exact answer for **all relative residue degrees**, rather than an upper bound for every nonprime absolute norm.

## Exact correction and inversion

For each conjugacy class [τ] of G use a representative τ and t=ord(τ). An unramified prime p of K in that class contributes to A_σ^ur exactly when
```
f=t/n is an integer and τ^f is conjugate to σ.
```
It then contributes z/t primes of E, all with relative residue degree f, and enters at N(p)^f≤x. Consequently
```
(n/z) A_σ^ur(x) = sum_(f≥1) (1/f)
   sum_([τ]: ord(τ)=fn, [τ^f]=[σ]) c_τ(x^(1/f)).
```
The f=1 term on the right is exactly the original target c_σ(x). A proper-power correction can occur only if ⟨σ⟩ is properly contained in a cyclic subgroup (up to conjugacy); when it is maximal cyclic there are no such unramified exceptions.

To prove the formula, use the ordinary unramified decomposition-group action on G/H: the primes of E above p are τ-orbits, with relative degree equal to the orbit length. This is the [Frobenius coset decomposition rule](https://www.math.toronto.edu/~ila/Algebraic%20Number%20Fields%20%28%20PDFDrive%20%29.pdf#page=112); equivalently the primes correspond to double cosets ⟨τ⟩\G/H. At a coset gH in an orbit of length f the transported relative Frobenius is g⁻¹τ^f g∈H. It is independent of the coset representative because H is abelian. If it equals σ, the order of τ^f is n, so t=fn because f divides t. Conversely if the displayed condition holds, the solutions g to g⁻¹τ^f g=σ form one transporter of size z. Quotienting by H gives z/n cosets, each with orbit length f: the intersection of ⟨τ⟩ with gHg⁻¹ already contains τ^f of order n and cannot be larger than n. Dividing by f counts z/t orbits.

There is also an exact finite inverse. Define T_f on conjugacy-class-indexed functions by the inner operation above, including x↦x^(1/f). Then T_f T_g=T_fg: each final class with the proper order ratio has a unique intermediate power class and the norm exponents multiply. Thus for a_σ=(n/z)A_σ^ur, the inverse is c=Σ_(f≥1) μ(f) T_f a/f. The sums are finite since no element order exceeds |G|. The distinction “ur” is necessary in this inversion; applying it to unrestricted A without tracking ramified terms is not justified.

## Conditional one-sided error budget

Primes counted by A−A^ur are unramified in L/E, so if ramified below in L/K their ramification in E/K is nontrivial by multiplicativity. Hence they divide the *relative* different. Their number times log 2 is at most ℓ_E−[E:K]ℓ_K, where ℓ_F=log|disc F|. The proper-power part consists only of primes of relative residue degree ≥2. At most floor([E:K]/2) such primes of E can lie above a single K-prime, and that K-prime has norm ≤√x. Thus, still with U denoting the original injection,
```
0 ≤ A−U ≤ floor([E:K]/2) d_K π(√x) + (ℓ_E−[E:K]ℓ_K)/log 2.
```
The first addend can be omitted for maximal cyclic H. One may also use the exact proper-power sum and the relative-different bound instead. In particular if G=H, E=K and A=U exactly.

With T=√x(ℓ_L+d_L log x), plug the original conditional abelian inequality |nA−Li(x)|≤CT into zc_σ=nA−n(A−U). The upper error is **CT**, with no transfer loss. Only the lower error pays n(A−U), with the separate exact and bounded versions above. This refines the large-range transfer; it does not alter the source's independent small-x estimate.

For example in C₄ with σ the element of order two, each order-four Frobenius class contributes half its count at √x after normalization. In S₃ a transposition generates a maximal cyclic subgroup, so its unramified proper-power correction is exactly absent. The following independent check verifies the transporter/orbit count on all 208 pairs of cycle types in S₂,…,S₆.

```js
const mul=(g,h)=>h.map(i=>g[i]);const key=g=>g.join("");const inv=g=>g.map((_,i)=>g.indexOf(i));
const ps=a=>a.length?a.flatMap((v,i)=>ps(a.filter((_,j)=>j!==i)).map(b=>[v,...b])):[[]];
let checked=0;
for(let N=2;N<=6;N++){
 const I=Array.from({length:N},(_,i)=>i),G=ps(I),allRep=new Map;
 const type=g=>{let z=[],seen=new Set;for(let i of I)if(!seen.has(i)){let n=0,j=i;while(!seen.has(j)){seen.add(j);n++;j=g[j];}z.push(n);}return z.sort().join(",");};
 for(let g of G)allRep.set(type(g),g);
 const reps=[...allRep.values()];
 const pow=(g,t)=>{let h=I;while(t--)h=mul(g,h);return h};
 const ord=g=>{let h=g,n=1;while(key(h)!==key(I)){h=mul(g,h);n++;}return n;};
 for(let s of reps){
  const n=ord(s),z=G.filter(g=>key(mul(g,s))===key(mul(s,g))).length,H=Array.from({length:n},(_,i)=>pow(s,i));
  let idx=new Map,A=[];
  for(let g of G)if(!idx.has(key(g))){for(let h of H)idx.set(key(mul(g,h)),A.length);A.push(g);}
  for(let t of reps){
   const b=ord(t),f=b/n,c=new Map,next=A.map(g=>idx.get(key(mul(t,g)))),seen=new Set;
   for(let j=0;j<A.length;j++)if(!seen.has(j)){
    let l=0,q=j;do{seen.add(q);q=next[q];l++;}while(q!==j);
    const g=A[j],x=mul(inv(g),mul(pow(t,l),g));
    if(key(x)===key(s))c.set(l,(c.get(l)||0)+1);
   }
   let wanted=(Number.isInteger(f)&&type(pow(t,f))===type(s))?[[f,z/b]]:[];
   if(JSON.stringify([...c])!==JSON.stringify(wanted))throw [N,s,t,[...c],wanted];
   checked++;
  }
 }
}
console.log(checked);
```
