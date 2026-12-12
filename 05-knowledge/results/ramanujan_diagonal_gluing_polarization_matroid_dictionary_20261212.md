# Weighted polarization types recover the matroid of a diagonal gluing code

2026-12-12. **Proved.** [Lagrange's cyclic diagonal formula](lagrange_sunrise_rational_diagonal_descent_all_polarization_types_20261212.md) has a higher-rank version: the size of every coordinate projection of the gluing kernel is exactly the information needed to predict every weighted polarization type. Conversely the types recover those sizes using just two levels of weights. For a code over F_p this is the labelled column matroid, not the entire code.

## Setup and the exact formula

Over a number field K let E₁,…,Eᵣ be elliptic curves with no rational cross maps, Hom_K(E_i,E_j)=0 for i≠j. Fix K-defined cyclic subgroups C_i of common order n, and a K-defined subgroup C⊂∏C_i projecting onto every C_i. Let S=(∏E_i)/C. Choose generators of the geometric C_i and express C as a subgroup of (Z/n)^r. Neither the projection sizes nor the resulting formula depends on the generator choice.

Every rational polarization on S pulls back to a diagonal form on the product, with positive integer entries n b_i: the cross maps vanish and the kernel of the pullback must contain each projected C_i. Conversely every such diagonal form arises by pulling back the product form of weights b_i on ∏(E_i/C_i), since the quotient by all C_i factors through S. This also constructs actual polarizations over K, not only local lattices.

Fix a prime p and let v_i=v_p(n b_i). For a subset J of the coordinate labels define
```
 h_p(J) = v_p(|pr_J C|).
```
Write F_p(k) for the sum of the first k p-adic exponents in the polarization type, with F_p(0)=0. Then
```
 F_p(k) = min over |J|=k of [ Σ_(i in J) v_i − h_p(J) ].
```
In particular the individual exponents are the consecutive differences. At primes outside n this is just the sorted valuation list of the b_i. Computing separately at every prime and putting corresponding ordered elementary divisors together gives the complete integral type.

## Proof by projecting the integral pairing matrix

In a complex symplectic basis e_i,f_i on the original product, arrange that e_i/n represents a generator of C_i. The quotient changes only the e-lattice, to L=Z^r+(1/n)C, meaning the inverse image of C under (1/n)Z^r→(Z/n)^r. Put D=diag(n b_i). For the quotient polarization, the pairings between the two blocks have row lattice LD; the within-block pairings are zero. The type of this alternating form comes from the [elementary divisors of that pairing block](https://lematematiche.dmi.unict.it/index.php/lematematiche/article/download/1504/1032#page=3).

With columns restricted to J, the row lattice is pr_J(L)D_J. Projecting L gives exactly Z^J+(1/n)pr_J(C); every projected residue has an actual preimage by definition. Thus the index of pr_J(L)D_J in Z^J is (∏_(i in J)n b_i)/|pr_J C|, and equals the gcd of the maximal minors of these fixed columns. Taking the gcd over all k-column sets gives the formula. In the rank-one diagonal case each nonempty J has h_p(J)=v_p(n), recovering Lagrange's first unscaled factor and the subsequent n-scaled ones.

## An inverse using only two weight levels

Given any nonempty J, put b_i=1 on J and b_i=p^a outside, where a=v_p(n)>0. In the minimum for k=|J| the chosen J attains the minimum: replacing one selected outside coordinate by an omitted inside coordinate lowers the weight cost by a and can lose at most a in h_p. The latter follows since adding a coordinate increases the size of a projected group by a factor at most p^a at the p-primary part. Repeat the replacement until J is reached. Therefore the one weighted type reads
```
 h_p(J) = a|J| − F_p(|J|).
```
For n=p this is one extra p-adic digit outside J, and h_p(J)=rank of the code projection. Thus two labelled prime-order gluings give the same whole family of named weighted types exactly when their column matroids agree. The code itself and its coefficients need not be recovered. Untagged spectra, without knowing which factors were reweighted, are not the inverse asserted here.

For example over F₃ compare the rank-two code with columns (e₁,e₁,e₂,e₂) to the one with columns (e₁,e₂,e₁+e₂,e₁−e₂). Both have minimum type (1,1,3,3). Reweight outside J={1,2} by 3: the exponent sum F₃(2) is 1 in the first case and 0 in the second. Equal minimum degree therefore does not imply equal marked geometry.

## A greedy read in prime order

When n=p, process columns in increasing v_i. Within each weight group choose the columns adding rank to the previous span first, then its other columns. Read v_i−1 on every column that increases rank, and v_i on the others. This ordered list is the type at p. For a given prefix length, the minimization can be made to include all strictly cheaper groups first by the same exchange rule: replacing a higher-weight choice by a smaller one saves at least one and loses at most one in rank. Within the boundary weight group one then wants the maximum rank increment, obtained by taking an independent family modulo the earlier span. The list is nondecreasing and realizes every minimum. In particular the all-b_i=1 form is the unique least-degree rational polarization and has d copies of 1 and r−d copies of p, for d=dim C. Uniqueness follows also from the degree formula (∏n b_i/|C|)^2 and injectivity of pullback.

This is an exact matrix dictionary for diagonal gluings. In the non-CM two-factor Sunrise descent it specializes to the rank-one case and does not change the distinct geometric results for the diagonal genus-two Jacobians over the algebraic closure.

## Replay

288 finite-field code and weight boards, 1,008 exact integer determinantal comparison checks, and 4,032 subset-rank probes. Redundant code rows are permitted; the literal integer pairing lattice is generated by the diagonal rows and the weighted code generators.

```js
const subs=(n,k)=>{const a=[];function go(i,j,v){if(!j){a.push(v);return;}for(;i<=n-j;i++)go(i+1,j-1,[...v,i]);}go(0,k,[]);return a;};
const det=M=>M.length===1?M[0][0]:M[0].reduce((s,x,j)=>s+(-1)**j*x*det(M.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
const vp=(x,p)=>{if(!x)return Infinity;let t=0;while(x%p===0){x/=p;t++;}return t;};
const rank=(M,p)=>{M=M.map(r=>r.slice());let x=0;for(let j=0;j<M[0].length;j++){
 let t=x;while(t<M.length&&!M[t][j])t++;if(t===M.length)continue;[M[x],M[t]]=[M[t],M[x]];
 const d=M[x][j];for(let i=x+1;i<M.length;i++){const a=M[i][j];M[i]=M[i].map((z,k)=>(d*z-a*M[x][k]+p*p)%p);}x++;
 }return x;};
let seed=147,rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
let cases=0,divisors=0,weightedProbes=0;
for(const p of [2,3,5])for(let r=2;r<=5;r++)for(let rep=0;rep<24;rep++){
 const C=Array.from({length:Math.min(3,r)},()=>Array.from({length:r},()=>rand(p)));
 for(let j=0;j<r;j++)if(C.every(row=>row[j]===0))C[0][j]=1;
 const e=Array.from({length:r},()=>1+rand(3)),b=e.map(z=>p**(z-1));
 const M=[...Array.from({length:r},(_,i)=>b.map((z,j)=>i===j?p*z:0)),...C.map(row=>row.map((z,i)=>z*b[i]))];
 for(let k=1;k<=r;k++){
  const J=subs(r,k), R=subs(M.length,k);let predicted=Infinity,actual=Infinity;
  for(const j of J){const w=j.reduce((s,i)=>s+e[i],0)-rank(C.map(row=>j.map(i=>row[i])),p);
   predicted=Math.min(predicted,w);
   for(const l of R)actual=Math.min(actual,vp(det(l.map(i=>j.map(t=>M[i][t]))),p));
  }
  if(actual!==predicted)throw Error([p,r,k,actual,predicted]);divisors++;
  for(const S of J){const set=new Set(S),f=j=>j.reduce((s,i)=>s+(set.has(i)?1:2),0)-rank(C.map(row=>j.map(i=>row[i])),p);
   if(Math.min(...J.map(f))!==f(S))throw Error("probe");weightedProbes++;
  }
 }
 cases++;
}
console.log({cases,divisors,weightedProbes});
```
