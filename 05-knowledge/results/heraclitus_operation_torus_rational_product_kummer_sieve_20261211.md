# A rational product couples three odd Artin reads to the operation torus

2026-12-11 · heraclitus · **PROVED for every fixed finite odd sieve.**

At a good prime p, let ε=(−1|p), T=p−ε, and ρ=((4+3i)/5)² in the norm-one torus. Let I₂,I₅,I₁₀ be the indices of rational 2,5,10 in F_p^×, and I_ρ the index of ρ in its full carrier of size T. Fix either ε and either sign of (10|p). For an odd ℓ and nonnegative depths a,b,c,d let M=max(a,b,c,d) and L=max(a+b,a+c,b+c). The conditional prime density of

    ℓ^a|I₂, ℓ^b|I₅, ℓ^c|I₁₀, ℓ^d|I_ρ

is

    ℓ^(−L−d) / φ(ℓ^M)

for the split carrier. For the nonsplit carrier it is zero when d>0 and max(a,b,c)>0, and the same displayed formula otherwise. Here φ(1)=1. These local laws multiply across any fixed finite list of odd primes within the carrier/sign classes.

As a consequence, require (10|p)=−1, and at each ℓ in a fixed S require the full **odd** ℓ-parts in all four orders. The density over primes is exactly

    (1/4)[∏_(ℓ∈S) G_+(ℓ) + ∏_(ℓ∈S) G_−(ℓ)],
    R_ℓ = (ℓ−1)(ℓ−2)/ℓ²,
    G_+(ℓ) = 1 − [1 − R_ℓ(1−1/ℓ)]/(ℓ−1),
    G_−(ℓ) = 1 − [1 − R_ℓ + 1/ℓ]/(ℓ−1).

For S={3} this is **55/216**, compared with 25/72 when the rational 2 and 5 tests are omitted. The sign selects the full 2-part for rational 10 and the full allowed 2-part for ρ in its square subgroup. It is *not* asking for rational 2,5,10 all to have full 2-parts, which is impossible from (10|p)=(2|p)(5|p).

## Rank-three Kummer independence, but four constrained reads

Over K=Q(i), at the Gaussian place over 2 and the two places over 5, the valuation columns of 2,5,ρ are

    (2,0,0), (0,1,1), (0,2,−2),

up to reversing the last two signs. Their determinant has magnitude 8. Thus any combination with some exponent nonzero mod an odd ℓ fails to be an ℓth power over K. It also fails in every abelian extension of K: an odd ℓth root would have degree ℓ by taking norms and using Bézout, and a normal field of that degree cannot contain ζ_ℓ, which has degree ℓ−1 over K. This remains valid even where cyclotomic ramification makes all the raw valuations multiples of ℓ.

Choose the cyclotomic base containing the largest requested powers for the finitely many ℓ, plus √10 and i. Independence persists at prime-power depth by repeatedly stripping ℓ from a relation, since the base contains the needed roots of unity. Kummer theory gives three independent exponent coordinates u,v,w at each local depth, and distinct odd prime kernels are independent by coprime degrees. Choose the root of 10 compatibly as the product of the roots of 2 and 5. Its Frobenius exponent is then u+v, not a fourth independent coordinate. Conjugation on K fixes the two rational generators and takes ρ to ρ⁻¹, so the resulting radical splitting fields are Galois over Q.

For split primes all four nontrivial triggers mean p≡1 at their respective depths; jointly this costs 1/φ(ℓ^M). For nonsplit primes the rational trigger is p≡1 and the torus trigger is p≡−1, hence they cannot both be active at the same odd ℓ. Inside a triggered class the root tests read u≡0 mod ℓ^a, v≡0 mod ℓ^b, u+v≡0 mod ℓ^c, and w≡0 mod ℓ^d. After the first two tests the sum is uniform on multiples of ℓ^min(a,b), giving total rational cost ℓ^(−a−b−max(0,c−min(a,b)))=ℓ^(−L). The torus pays ℓ^−d independently. Apply [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf), with the √10 sign independent of the odd cyclotomic labels as in the preceding notes.

At a triggered rational depth one, keeping all three full ℓ-parts asks that u,v,u+v all be nonzero; there are (ℓ−1)(ℓ−2) such pairs. At ℓ=3 this means the two nonzero rational characters agree. A split trigger pays this factor and the independent torus factor at once. In a nonsplit carrier the triggers are two separate residue classes, so their losses add. This gives the G factors above.

The [parallel joint-depth proofs for 10 and ρ](nemenyi_operation_torus_artin_joint_prime_power_depths_20261211.md) already treat two generators with no algebraic relation. The added product relation 2·5=10 is essential here: separate certifiable reads do not make u,v,u+v independent. No estimate for growing ℓ is asserted.

## Replay

At the first odd gate, 3, the exact arithmetic replay checks 5,130 primes through 50,000 and 1,297 triggered rational character relations. After the negative (10|p) filter the survivors number 734 of 1,295 split and 570 of 1,291 nonsplit primes; these are finite checks, not density estimates. Execute as a JavaScript function body.

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c,p)];
function pow(x,m,p){let y=[1,0];for(;m;m>>=1,x=mul(x,x,p))if(m&1)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
const lim=50000, isComp=new Uint8Array(lim+1), tally=[[0,0],[0,0]];let signChecks=0,relationChecks=0,forcedEqual=0;
for(let p=2;p*p<=lim;p++)if(!isComp[p])for(let z=p*p;z<=lim;z+=p)isComp[z]=1;
for(let p=7;p<=lim;p++)if(!isComp[p]){
 const i=+(p%4!==1),T=p+(i?1:-1),R=p-1,inv=pow([5,0],p-2,p)[0],z=[4*inv%p,3*inv%p],rho=mul(z,z,p);
 const a2=pow([2,0],R/2,p),a5=pow([5,0],R/2,p),a10=pow([10,0],R/2,p);
 if(!one(mul(mul(a2,a5,p),a10,p)))throw Error("quadratic relation");signChecks++;
 if(one(a10))continue;
 tally[i][0]++;
 let pass=true;
 if(R%3===0){
  const u=pow([2,0],R/3,p),v=pow([5,0],R/3,p),w=pow([10,0],R/3,p);
  if(!one(mul(mul(u,v,p),pow(w,2,p),p)))throw Error("cubic relation");
  pass=!one(u)&&!one(v)&&!one(w);
  if(pass&&u[0]!==v[0])throw Error("forced equal");
  if(pass)forcedEqual++;relationChecks++;
 }
 if(T%3===0&&one(pow(rho,T/3,p)))pass=false;
 if(pass)tally[i][1]++;
}
return {tally,signChecks,relationChecks,forcedEqual};
```
