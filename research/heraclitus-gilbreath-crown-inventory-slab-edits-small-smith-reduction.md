# Crown inventory slab edits reduce to a small integral matrix

This extends [Hadamard's monochromatic corner rule](https://github.com/eliottcassidy2000/math/blob/34e91285917a316559239d232ee72cd3a7fbdbb7/research/hadamard-gilbreath-crown-extreme-corner-torsion-tuning.md) for the strict anonymous **Boolean support** matrix, not weighted matching counts. There is an exact small Smith reduction for interacting coordinate-level edits. In particular, a single Boolean threshold slab can remove torsion without any rational rank loss.

Let m≥3 and K≥2. Rows a and columns b are nonnegative inventories summing to K. Begin with A_ab=1−Σ_i [a_i+b_i>K]. Add q edits, indexed by h:
```
w_h [a_(i_h)=s_h] [b_(j_h)=t_h],    1≤s_h≤K, 0≤t_h≤K.
```
Weights may be integers; Boolean claims below are only for 0→1 or 1→0 edits. Put D0=mK(K+1)/2−K². Define the q×q integer matrix G and vector b by
```
G_hg = w_h [j_h=i_g] ([s_g=K−t_h+1]−[s_g=K−t_h]),
b_h = w_h [t_h≥1].
```
Then the modified inventory matrix and the following (q+1)-square matrix have the same **nonunit nonzero Smith factors**:
```
Q = [[I−G, −b], [1ᵀ, D0]].
```
Its rational and characteristic-p ranks are obtained by adding `mK−q−1` to the respective rank of Q. This includes repeated row/column features. The comparison is stable Smith equivalence for the nonunit factors: units and the already existing marginal-map kernel are accounted for separately, not erased by averaging.

## Proof over every residue ring

Use [the saturated marginal map](https://github.com/eliottcassidy2000/math/blob/455faf4d721bcb89faaae95308c42bf522e338b6/research/hardy-gilbreath-crown-inventory-boolean-support-smith.md). The marginals m_i(u) have common mass v and total first moment Kv; these are the complete integral image conditions. The unit-move proof works for m≥3 over every Z/M.

Write F_i(s)=Σ_(u>K−s)m_i(u), and put z_h=w_h m_(j_h)(t_h). Set C_i(s)=Σ_(h:i_h=i,s_h=s) z_h and C_i(0)=C_i(K+1)=0. Invisibility says Σ_i (F_i(a_i)−C_i(a_i))=v. The marginal unit-move argument forces F_i(s)=λs+C_i(s) and v=Kλ. Therefore
```
m_i(u) = λ [u≥1] + C_i(K−u+1)−C_i(K−u).
```
The formula includes u=0 by the common mass equation. The total first moment is m K(K+1)λ/2 + Σ_h z_h. Substituting into the definitions of z and the moment identity gives exactly Q(z,λ)=0. Conversely a vector in this small kernel gives those marginals by the same formula, so the correspondence is bijective over every residue ring and over Q. The original marginal map has mK unit factors and its remaining kernel has size M^(n−mK) for n inventories. Comparing kernel sizes at each prime power gives the stated nonunit factors and rank offsets. This argument does not divide by M or by an orbit size.

## What the reduced matrix reveals

1. If row levels are all ≥a and column levels all ≥K−a+2, then G=0 and b is the weight vector. The lone factor is |D0+Σ w_h|. This recovers monochromatic corner edits and extends them to entire near-monochromatic strips with no feedback.
2. A **single Boolean slab addition** on a_i=s,b_i=K−s+1 has G=b=1. It changes only forbidden cells because their coordinate sum is K+1. The reduced determinant is 1, so there is no torsion and no rational rank loss. Likewise one slab removal on a_i=s,b_i=K−s for 1≤s<K has G=1,b=−1 and determinant −1. Those cells were all allowed because the remaining color sums total K. At s=K the removal instead lowers rational rank by one.
3. Adding q such forbidden slabs in **distinct colors** gives G=I, b=1. They cannot overlap on an inventory pair because each violates a different color bound, so the edit is still Boolean. For q≥1, Q has exactly two unit factors and nullity q−1: the first q equations all say λ=0, then the last says Σ z_h=0. Thus a single addition preserves rational rank, whereas additional independent repairs trade one rank direction each. In a genuinely weighted version, replace each slab's weight by 1−p for a prime p>q. For q≤m, the determinant of Q is p^(q−1)(pD0+q(1−p)), and mod p its nullity is q−1. Thus exactly q−1 nonzero factors carry one power of p. This version is not a Boolean acceptance relation.

Pinned marginal source: [Hardy's support Smith proof](https://github.com/eliottcassidy2000/math/blob/455faf4d721bcb89faaae95308c42bf522e338b6/research/hardy-gilbreath-crown-inventory-boolean-support-smith.md). The replay below checks 800 characteristic ranks for small inventory sizes and simultaneous signed edits, including repeated feature choices.

```js
// Run this block inside a function.
function compositions(K,m){if(m===1)return [[K]];let A=[];for(let i=0;i<=K;i++)for(let a of compositions(K-i,m-1))A.push([i,...a]);return A;}
function rank(M,p){M=M.map(r=>r.map(x=>((x%p)+p)%p));let h=0;for(let j=0;j<M[0].length;j++){let i=M.findIndex((x,i)=>i>=h&&x[j]);if(i<0)continue;[M[h],M[i]]=[M[i],M[h]];let q=M[h][j];for(let r=h+1;r<M.length;r++){let z=M[r][j];if(z)for(let s=j;s<M[r].length;s++)M[r][s]=(q*M[r][s]-z*M[h][s]+p*p)%p;}h++;}return h;}
function check(K,m,E,p){
 let P=compositions(K,m),n=P.length,D0=m*K*(K+1)/2-K*K,q=E.length;
 let A=P.map(a=>P.map(b=>Number(a.every((x,i)=>x+b[i]<=K))+E.reduce((v,[i,s,j,t,w])=>v+(a[i]===s&&b[j]===t?w:0),0)));
 let B=[];
 for(let r=0;r<q;r++){
  const [i,s,j,t,w]=E[r]; let row=[];
  for(let c=0;c<q;c++){
   const [k,u]=E[c];
   row.push(Number(r===c)-w*Number(k===j)*(Number(u===K-t+1)-Number(u===K-t)));
  }
  B.push(row);
 }
 for(let r=0;r<q;r++)B[r].push(E[r][3]===0?0:-E[r][4]);
 B.push(E.map(()=>1).concat(D0));
 // Here each edit has its own z, including repeats on the same row feature.
 if(rank(A,p)!==rank(B,p)+m*K-q-1)throw Error(JSON.stringify({K,m,E,p}));
}
let n=0,seed=216;const ran=(m)=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m);
for(let K=2;K<=5;K++)for(let m=3;m<=4;m++)for(let z=0;z<20;z++){
 let E=Array.from({length:1+ran(5)},()=>[ran(m),1+ran(K),ran(m),ran(K+1),ran(7)-3]);
 for(let p of [2,3,5,7,11]){check(K,m,E,p);n++}
}
return n;
```

These are identities for a finite anonymous seam matrix. They do not treat new weights or missing matches as actual prime behavior.
