# The full permutation symmetry budget for prime Paley power roots

Fix p≡5 mod 8 prime and either Paley flip board A on F_p. A physical root is a binary symmetric zero-diagonal matrix T with T^(2^a 3^e)=A, where a,e≥0. Set

    s=(p−1)/4,   v=v_3(p−1),   t=v_3(ord_p(2)),   D=3^e.

Then there is no root if e>v. Otherwise the largest order of **the full vertex automorphism group** of a root is

| Regime | Maximum, over all physical roots |
|---|---:|
| e=0 | p(p−1)/2 |
| 1≤e≤t | p(p−1)/(2·3^(v−t+e)) |
| t<e≤v | (p−1)/(2·3^e) |

The last line turns [Ramanujan's affine bound](ramanujan_paley_power_root_multiplier_symmetry_20261212.md) into a global one: **26 is the full automorphism maximum at 157 for sixth roots**, with no non-affine exceptions. The middle line computes the largest multiplier group that survives **together with translations**, a different optimization from the multiplier-only problem. For sixth roots at p=13,37,61,109 the respective global maxima are 26, 222, 610, 654.

## Why the full group is affine

Any permutation preserving T preserves A=T^(2^a 3^e), as permutation conjugation commutes with powers. The automorphism group of A is transitive (translations act) and not 2-transitive (it preserves edges and nonedges). By [Burnside's prime-degree theorem, with Müller's proof](https://arxiv.org/abs/math/0310200), it is solvable. Its minimal normal subgroup is elementary abelian and transitive: its orbits form blocks, which have equal size dividing p, and singleton orbits would mean the subgroup acts trivially. A transitive abelian faithful subgroup is regular, since any point stabilizer then fixes every point. Hence this nontrivial normal subgroup has order p. As permutations of p points, the Sylow p-subgroups have order p. The normal one is therefore exactly the translation group already present. Its normalizer is the affine group on the physical F_p: conjugation acts by an invertible scalar on translations, and an affine shift accounts for the image of zero. Among affine maps exactly the residue multipliers preserve either fixed Paley target. This rules out non-affine automorphisms of every root.

A subgroup of this affine group either contains all translations, or injects into the cyclic multiplier group. In the latter case a generator with multiplier different from 1 has a fixed point, and a translation conjugates the subgroup to a multiplier subgroup. Thus [Riemann's existence and translation tests](riemann_tournament_paley_sixth_roots_13_157_rotation_gap_20261212.md) and Ramanujan's fixed multiplier test settle the no-translation regime, leaving only the simultaneous case.

## Simultaneous translations and multipliers

Take a residue subgroup M containing inversion. A translation-invariant root is a circulant; symmetry already forces inversion, so excluding it from M cannot lead to a larger maximum. Label the nonconstant Fourier modes by j in F_p^×. Its scalar eigenvalue μ_j is constant on M-cosets and satisfies μ_(2j)=μ_j² by binary Frobenius. Each cycle of doubling on this quotient has length

    l = ord(2 in F_p^×/M),    I=[F_p^×:M].

Since 2 is a nonsquare, l is even. The target Fourier value at each nonconstant mode is a primitive cube root; it too is constant on M and alternates under doubling. Choosing μ at one member of a cycle is therefore equivalent to choosing a scalar in F_(2^l) with μ^(2^a 3^e)=λ, for the specified primitive cube root λ. There are exactly D choices when 2D divides l and none otherwise, since v_3(2^l−1)=1+v_3(l). Propagate by squaring around the cycle. The inverse Fourier transform is binary by that Frobenius relation and symmetric by inversion. Set its constant-mode value to zero; for a symmetric circulant in odd order the row sum equals the diagonal entry, so it is a physical adjacency. This proves the exact count D^(I/l) in each feasible subgroup chart.

Because F_p^× is cyclic, writing 2 as a power of a generator shows that v_3(l)=max(0,v_3(I)−v+t). For e>0, feasibility requires v_3(I)≥v−t+e. The least feasible index is 2·3^(v−t+e), which divides (p−1)/2 exactly when e≤t (it is automatically an even index and its subgroup contains inversion). At this index l=2D because l divides I and prime-to-3 part of I is 2. Thus the maximum is achieved by exactly D^(3^(v−t)) labeled roots for the specified target in the translating regime. Their full automorphism group has the same order, since the group already attains the global bound, and the largest eligible multiplier group is unique in the cyclic quotient. When e=0 the index can be 2, and the root is unique within the maximum group; directly the power of two is invertible on the order-three scalar chart.

Finally if translations are available, the affine group constructed has order at least p, whereas a group with no translation has order at most (p−1)/2. This completes the comparison.

## Replay

Tests the quotient optimization against all eligible subgroup indices at prime p≡5 mod 8 up to 2000 (1,028 tests), and enumerates literal symmetric circulants at 5 and 13. At 13 all three sixth roots in the translating chart have exactly two multipliers and thus 26 total symmetries. The larger cases and exclusion of arbitrary permutations use the proof, not brute force.

```js

const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const val=n=>{let z=0;while(n%3===0){z++;n/=3;}return z;};
function ord(p,ex=1){let x=1,a=1;for(let i=0;i<ex;i++)a=a*2%p;for(let t=1;t<p;t++){x=x*a%p;if(x===1)return t;}throw Error('order');}
let tests=0;
for(let p=5;p<=2000;p+=8)if(prime(p)){
 const v=val(p-1),t=val(ord(p));
 for(let e=0;e<=v+1;e++){
  const D=3**e;let best=0;
  const req=e===0?2:2*3**(v-t+e);
  for(let index=2;index<p;index+=2)if((p-1)%index===0&&((p-1)/index)%2===0){
   const l=ord(p,(p-1)/index);
   if(l%(2*D)===0){if(!best)best=index;}
   tests++;
  }
  if(best!==(e<=t?req:0))throw Error([p,e,best,req]);
 }
}
function cmul(A,B,p){const R=new Uint8Array(p);for(let i=0;i<p;i++)if(A[i])for(let j=0;j<p;j++)if(B[j])R[(i+j)%p]^=1;return R;}
for(let p of [5,13]){
 const Q=new Uint8Array(p);for(let i=1;i<p;i++)Q[i*i%p]=1;
 const n=(p-1)/2;
 for(let e=0;e<=1;e++){
  let counts=new Map(),k=2*3**e;
  for(let m=0;m<1<<n;m++){
   const R=new Uint8Array(p);for(let j=1;j<=n;j++)if((m>>(j-1))&1)R[j]=R[p-j]=1;
   let Z=R;for(let i=1;i<k;i++)Z=cmul(Z,R,p);
   if(Q.some((x,i)=>x!==Z[i]))continue;
   let s=0;for(let a=1;a<p;a++)if(!R.some((x,i)=>x!==R[i*a%p]))s++;
   counts.set(s,(counts.get(s)||0)+1);
  }
  console.log(p,k,[...counts]);
 }
}
console.log('quotient tests',tests);

```
