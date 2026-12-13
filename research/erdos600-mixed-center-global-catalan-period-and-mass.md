# The full mixed-center Catalan period group is an ordinal-free signed layer computation

**Proved in the central-fibre chart model of Erdős #600.** The [Catalan local lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) and [shared-width signed constraint](https://github.com/eliottcassidy2000/math/commit/c35c3442513f629b848578fd4dc0747d0bc742e5) extend to **different numbers of centers on different charts**. The global rounding-loss period group and the eventual attainable total shore masses can both be read from prime layers of the actual overlap graph. There is no claim that a general #600 extremizer supplies these charts.

Let H be the shore graph, with a one-page chart on each edge e=uv and even center width 2k_e, k_e>=2. Restrict to the common deep central chambers where the exact local period law holds, and use any page cap at least 2. Write C_e for Catalan(k_e) and M_e=(2k_e+1)C_e. The sharp zero-loss constraints are

    C_e | w_u, C_e | w_v,   M_e | w_u+w_v.

Let L be the lattice of integer width vectors satisfying all constraints, and D=lcm_e M_e. This is also the exact eventual period lattice of the summed rounding loss in the common deep region. Indeed every member leaves each local chart loss invariant; conversely, a global period translates a deep zero-loss width vector (e.g. a sufficiently large constant multiple of D) to another zero-loss vector, since the local losses are nonnegative. The difference belongs to L. This uses the actual chart-sum factorization, not a new estimate for its objective.

## Independent signed digit layers

Fix a prime q dividing D. Put B=v_q(D), a_v=max over incident e of v_q(C_e), and b_e=v_q(M_e), with a_v=0 for isolated vertices. At layer t=1,…,B, keep all vertices, draw edge e if b_e>=t, and mark a vertex if a_v>=t. Let f_t be the number of bipartite connected components with **no mark**, counting unmarked isolated vertices.

For odd q use canonical balanced base-q digits modulo q^B. Negation just negates every digit: both the full digit vectors and every truncated vector give unique residue representatives. Thus node divisibility fixes its first a_v digits to zero; each retained edge forces opposite digits at its two ends. A marked component is zero, and an odd cycle forces zero since 2 is invertible. On each unmarked bipartite component exactly one digit remains free, with signs determined by the bipartition. For q=2, b_e=v_2(C_e), so active edges already have both endpoints marked; ordinary binary digits suffice. Importantly each low-layer solution extends to a full solution by padding higher digits with zero.

It follows that the q-primary part of the global period group Z^V/L has **exactly |V|-f_t invariant factors with exponent at least t**. To see this, reduce L modulo q^t; its image has q^(Σ_(s<=t) f_s) elements, by the extension just proved. The quotient of the period group by q^t therefore has order q^(Σ_(s<=t)(|V|-f_s)). Taking successive differences gives the claimed invariant-factor counts. Combine the prime parts by CRT if invariant factors, rather than primary factors, are desired.

## Exact total-mass obstruction

For each free bipartite component U in layer t, let δ_U be the imbalance of its two sides, with either sign. The total shore-width sum receives contributions q^(t-1)δ_U times the free digit. Put

    e_q = min(B, min_(free U at layer t) (t-1 + v_q(δ_U))),

taking v_q(0)=infinity and an empty inner minimum as infinity. The attainable sums modulo q^B are exactly the multiples of q^e_q. Necessity follows digit by digit. For sufficiency the permitted width vectors form a subgroup, and selecting one free digit alone gives each of the stated generators, so their gcd gives precisely its sum image.

Hence for **every sufficiently large total mass N**, a wholly tight allocation in the deep central chambers exists iff N is divisible by the product Δ of q^e_q. For sufficiency choose the correct residue vector modulo D, lift it to positive widths of total N by distributing the required multiples of D as evenly as possible, and then all width ratios tend to one. This last step presumes the chart centers and graph are fixed while N tends to infinity; finite side intervals impose additional restrictions.

## A five-cycle calculation

With four centers on every chart of a five-cycle, C=2 and M=10. Every vertex must be zero on the modulus-5 layer because the entire graph is an odd cycle; the global period group is (Z/10)^5, and the attainable eventual total masses are multiples of 10.

Now replace only one private center's width by eight, giving C=14 and M=126 for that edge. The modulus-5 layer is now a path: one free component has imbalance 1. At 3 and 7 an isolated vertex leaves either sum unconstrained. All widths remain even. The new period group has primary factors (Z/2)^5, Z/9, (Z/5)^4 and (Z/7)^2; **every sufficiently large even mass is attainable**, though the old same-center chart had the stronger mass divisibility. The five-cycle shore graph is triangle-free, so adding a private center to each edge realizes the host without accidental triangles. This is a global compatibility calculation, not a proof that such a heterogeneous allocation dominates every alternative.

A finite replay checked 224 small prime-primary instances against all width residues, including sum images. The computation layer used in that replay is:

```js
function lattice(n,E){ // E: [u,v,C,M] with C dividing M and M/C odd
 const prime=[];let X=1;for(const [u,v,C,M] of E){X=Math.max(X,M);for(let p=2,t=M;p<=t;p++)if(t%p===0){if(!prime.includes(p))prime.push(p);while(t%p===0)t/=p;}}
 const val=(x,p)=>{let a=0;while(x%p===0){a++;x/=p;}return a;};
 return prime.sort((a,b)=>a-b).map(p=>{
   const A=Array(n).fill(0);
   const EE=E.map(([u,v,C,M])=>{const a=val(C,p);A[u]=Math.max(A[u],a);A[v]=Math.max(A[v],a);return [u,v,val(M,p)];});
   const B=Math.max(0,...EE.map(x=>x[2]));let mass=B,census=[];
   for(let t=1;t<=B;t++){
    const G=Array.from({length:n},()=>[]);for(const [u,v,b] of EE)if(b>=t){G[u].push(v);G[v].push(u);}
    const S=Array(n).fill(0),free=[];
    for(let i=0;i<n;i++)if(!S[i]){
     S[i]=1;const Q=[i];let flag=false,s=0;
     for(const u of Q){flag||=A[u]>=t;s+=S[u];for(const v of G[u]){
      if(!S[v]){S[v]=-S[u];Q.push(v);}else if(S[v]===S[u]&&p!==2)flag=true;
     }}
     if(!flag){free.push([Q,s]);if(s)mass=Math.min(mass,t-1+val(Math.abs(s),p));}
    }
    census.push(n-free.length);
   }
   return {p,B,census,mass};
 });
}
```
