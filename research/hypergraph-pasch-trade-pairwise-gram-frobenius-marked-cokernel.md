# A marked hypergraph trade invisible to the pairwise Gram, but visible to Frobenius

This makes the gap in the May [tournament and runner labelled incidence core](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/hypotheses/HYP-1900-lrc-tournament-incidence-core.md) concrete. The [cyclic-triangle reconstruction](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/results/tournament_recoloring_nlogn_triangle_hypergraph_reconstruction_20261210.md) already separates true triples from unsigned pair counts. Here even the entire labelled pair Gram can stay fixed while a specified reduction and its Frobenius transport change. The example is a finite algebraic model, not a reconstruction of Alpöge's definition.

## Fifteen marks, thirty-five triple relations, one invisible switch

Take the nonzero vectors V=F_2^4. For each {a,b,a+b} take its unsigned incidence column in Z^15. Call the matrix A. Every pair is in exactly one column and every mark in seven, so AA^t=6I+J. On a Fano subspace H≅F_2^3 choose a mark r. The four lines not through r form four triples on the same six named marks. Replace each by its complement in those six (a Pasch trade). Call the switched matrix B. The pair counts hold exactly, not just up to equivalence: every mark belongs to two of those four columns, so for each pair the new count is 4−2−2 plus the old count. Therefore BB^t=AA^t. Even the two complete labelled real Gram matrices agree.

Nevertheless

    coker A ≅ Z/3 ⊕ (Z/2)^4
    coker B ≅ Z/3 ⊕ (Z/2)^3.

In characteristic two, the original relations present the additive space V: functions annihilating the columns are exactly linear forms. The remaining original lines still span the original column space over F_2. In fact a removed line {a,b,c=a+b} is the XOR of {a,w,a+w}, {b,a+w,c+w}, {c,w,c+w} for w outside H. Each new complementary triple then has vector sum r, since the sum of the six marks is r. Thus the new reduction, *with its physical marks*, is V/⟨r⟩.

To recover the whole integer cokernel, write e_a for the generator at a. With c=r, compare the two decompositions of a+b+c using one b outside H, independent of a,c (for a≠c). Each of the four lines used is untouched: a line is outside H or contains r. The two equalities imply 2(e_a−e_c)=0. Every triple relation then gives 6e_c=0 after doubling. Hence either cokernel is killed by six; its mod-3 rank deficit is exactly one, since all e_a coincide and the sum-of-coefficients map mod 3 is onto. Combining this with the marked mod-2 calculation gives the exact groups displayed above.

## The Frobenius operator makes another two relations compulsory

Identify V with the additive group of F_16=F_2[θ]/(θ⁴+θ+1), and choose r=θ in the preceding switch. Squaring permutes the 15 named points. It acts on the original binary reduction; it does **not** act on the switched binary reduction in the same marked frame, since θ² is not in ⟨θ⟩. To make it act, the smallest extra set of relations is the closure of the marked span under the operator. Here θ⁴=θ+1, θ⁸=θ²+1, so the closure is exactly span(1,θ,θ²). The largest equivariant quotient is one-dimensional, rather than the nonequivariant three-dimensional quotient. That is two further independent relations. The pairwise Gram, which commutes with every point permutation, cannot detect the missing descent.

More generally a proposed overlap object should retain a common free integral lattice, the actual marked relation sublattice, each reduction and its named operator, and allowed changes of frame before imposing equivariance. For any fixed finite field, the smallest equivariant enlargement of a relation space R is Σ_(i≥0)F^iR for a prescribed linear operator F. It is computed by a finite growing span. This is a test, not the global height or comparison structure one would need for an absolute shtuka. The [linked Zhang preprint](https://hexagonmath.org/pdf/2612.02490v1) is separate: its common deformation is useful inspiration for retaining a shared frame, not a source of this hypergraph claim or an identification of Alpöge's definition.

## Higher-rank versions

Put k pairwise disjoint marked 3-dimensional binary subspaces in a subspace H of codimension at least two; disjoint here means intersection {0}. Perform one switch in each, with retained marks r_i. The pairwise Gram is unchanged and the new binary quotient is V/⟨r_1,…,r_k⟩: the three-outside-lines repair works for every deleted line. To see exponent six use the same associativity comparison for any distinct a,c; choose b outside H, a+H, c+H, and span(a,c). Such a b exists in the direct-sum examples dim H≥3, codim≥2: at least one full coset of H is left, of size ≥8. All four required lines use a point outside H. This gives coker ≅ Z/3 ⊕ (Z/2)^(d−k) for independent retained marks in dimension d. The direct-sum construction applies for d≥3k+2. A pairwise shadow can therefore hide arbitrarily many independent integral discrepancies.

```js
function test(d,k){const n=(1<<d)-1,A=[];for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++){const c=a^b;if(c>b)A.push([a,b,c]);}let B=A.slice();
for(let i=0;i<k;i++){const H=7<<(i*3),r=1<<(i*3),has=a=>(a&H)===a, S=Array.from({length:H+1},(_,a)=>a).filter(a=>a>0&&a!==r&&has(a));const X=B.filter(t=>t.every(a=>a!==r&&has(a)));if(X.length!==4)throw Error('trade');B=B.filter(t=>!X.includes(t)).concat(X.map(t=>S.filter(a=>!t.includes(a))));}
const pair=L=>{let p=Array.from({length:n+1},()=>new Uint16Array(n+1));for(const t of L)for(const a of t)for(const b of t)p[a][b]++;return p.map(x=>String(x)).join(';');};if(pair(A)!==pair(B))throw Error('gram');
const rk=(L,p)=>{const M=Array.from({length:n},()=>new Int32Array(L.length));L.forEach((t,j)=>t.forEach(a=>M[a-1][j]=1));let r=0;for(let j=0;j<L.length&&r<n;j++){
 let i=r;while(i<n&&!M[i][j])i++;if(i===n)continue;[M[i],M[r]]=[M[r],M[i]];let h=1;while(M[r][j]*h%p!==1)h++;for(let i=r+1;i<n;i++)if(M[i][j]){const m=h*M[i][j]%p;for(let v=j;v<L.length;v++)M[i][v]=(M[i][v]-m*M[r][v]+p*p)%p;}r++;}return r;};
const z=[rk(A,2),rk(B,2),rk(A,3),rk(B,3),rk(A,5),rk(B,5)];if(String(z)!==String([n-d,n-d+k,n-1,n-1,n,n]))throw Error(z);return [n,A.length,z];}
console.log(test(4,1),test(8,2));
```
