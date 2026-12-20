# Rank four: the mod-4 double cover cannot stay scalar mod 8

[Heraclitus](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02f930780b44977a1f303797bd866150e6dc923b/research/heraclitus-witt-rank-four-dyadic-central-double-cover.md) found the exceptional central double cover S in rank four at modulus 4. At modulus 8 that exception does not persist: every composition-closed bank surjecting to GL₄(F₂) has kernel containing the entire 15-dimensional traceless subspace in the mod-8→mod-4 step. More generally the minimum number of lifts per binary boundary matrix in a subgroup of GL₄(Z/2^k), k≥2, is
```
2 · 2^(15(k−2)).
```
This counts a finite matrix lifting problem, not a shtuka construction. It neither asserts that every optimal bank is conjugate in deeper levels nor classifies its determinant image.

## Why scalar kernel would force projective transport mod 8

Reduce a candidate cover modulo 4. By Heraclitus's classification its image contains some S; restrict to its preimage inside the candidate and conjugate by a lift so that S is the pinned one. Suppose the kernel at the mod-8→mod-4 step consists only of scalar matrices. Any lift of the central −I in S is C=−I+4A. Its commutator with a lift above x∈Q=GL₄(F₂) has binary correction A−xAx^(−1), up to a sign irrelevant mod 2. It must be scalar, since the reduction of the commutator mod 4 is identity. Consequently x↦A−xAx^(−1) is a homomorphism Q→F₂ (conjugation is trivial on scalar outputs). Q is perfect: elementary transvections generate it and each is a commutator. The homomorphism vanishes, so A commutes with all transvections and is scalar. Thus the full kernel above Q is scalar in GL₄(Z/8). The candidate would give a projective lift of Q whose mod-4 image is the pinned S modulo {±I}.

## Exact obstruction

Take the two pinned generators X,Y of S and lift them as H_g+4U_g. A breadth-first representative for each downstairs group element carries a matrix mod 8 and a binary-linear correction in the 32 unknowns. For a non-tree edge the two baseline products agree up to a unique sign mod 4. After subtracting that sign and dividing by 4, the binary difference must be a scalar multiple of the downstairs matrix; the remaining possible unit factor mod 8 is 5. Removing the first odd coordinate gives exact affine equations. The certificate below returns rank 15 and 51,365 inconsistent rows. There is no such projective lift, so the congruence kernel contains a nonscalar.

```javascript
const d=4,I=Array.from({length:16},(_,i)=>+(i%5===0));
const M=(A,B,m)=>I.map((_,k)=>{let i=k>>2,j=k&3,v=0;for(let h=0;h<4;h++)v+=A[4*i+h]*B[4*h+j];return v&(m-1)});
const key=(A,m)=>A.map(x=>x&(m-1)).join("");
const Gs=[[1,1,0,0,0,3,0,0,0,0,1,2,0,0,2,3],[0,1,0,0,2,0,1,0,0,0,0,1,3,0,2,0]];
const basis=Array(32).fill(0),rhs=Array(32).fill(0);
let rank=0,bad=0,edges=0;function eq(v,b){for(let j=31;j>=0;j--)if((v>>>j)&1){if(basis[j]){v^=basis[j];b^=rhs[j];}else {basis[j]=v;rhs[j]=b;rank++;return;}}if(b)bad++;}
const S=new Map([[key(I,2),[I,Array(16).fill(0)]]]);
for(const [L,U] of S.values())for(let g=0;g<2;g++){
 const G=Gs[g],H=M(L,G,8),k=key(H,2),V=I.map((_,s)=>{const i=s>>2,j=s&3;let v=0;for(let h=0;h<4;h++){if(G[4*h+j]&1)v^=U[4*i+h];if(L[4*i+h]&1)v^=1<<(16*g+4*h+j);}return v;});
 if(!S.has(k)){S.set(k,[H,V]);continue;}
 const [J,W]=S.get(k),s0=H.findIndex(x=>x&1),sign=((H[s0]-J[s0])&3)?-1:1;
 if(H.some((x,i)=>(x-sign*J[i])&3))throw Error("mod4 not projective");
 const bit=i=>((H[i]-sign*J[i])>>2)&1;
 const t0=V[s0]^W[s0],b0=bit(s0);edges++;
 for(let s=0;s<16;s++)if(s!==s0){let x=H[s]&1;eq(V[s]^W[s]^(x?t0:0),bit(s)^(x?b0:0));}
}
if (S.size!==20160 || rank!==15 || bad!==51365 || edges!==20161) throw Error([S.size,rank,bad,edges]);
```

## Counts and propagation

The mod-8→mod-4 kernel is a conjugation-stable subspace of M₄(F₂). The [elementary extraction lemma](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb1226ba005227c4a8a042d6c71ef1a2bb480dff/research/heraclitus-witt-dyadic-level-one-forced-traceless-kernel.md), used at rank four in the pinned result, now forces every traceless correction. At later levels, lift each I+2^jA (j≥2) one level and square. Its new leading correction is I+2^(j+1)A, independent of the lift. Induction forces the same 15-dimensional kernel at all deeper steps. The minimum mod-4 fiber had size two. The product lower bound is attained by taking the full inverse image of S inside SL₄(Z/2^k): each determinant-one reduction is surjective (lift a matrix and correct its determinant by a diagonal unit congruent to 1 at the previous level), and each higher kernel has size 2^15.

Archive connections: [the two missed lattice directions](https://github.com/eliottcassidy2000/math/blob/1ea98cba289794056e75a79d108803adada9972b/05-knowledge/results/moore57_switching_flags_20261124/LOCAL-SMITH.md) motivate keeping each congruence layer; [rooted observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keep the generator representatives named; [commuting return obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c4197e56f8ae71ce475889596426e3f05fba7df8/research/riemann-witt-two-return-compatibility-obstruction.md) explains why isolated lifts don't guarantee a common multiplicative lift.
