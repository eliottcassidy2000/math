# Ramified fixed exterior classes of complete-comparison replication

## Setup and closed results

Use the graded quotient of [the exterior inflation theorem](https://github.com/eliottcassidy2000/each-problem/commit/51d277a5ba5abee2f7579231ea3729cd2a387795): on N=kn sites arranged in n fibers of size k, with coefficient ring R=Z/p^a, a=v_p(N)>0, the degree-one comparison module is
[
M=\{x\in R^N:\sum x_i=0\}/R\mathbf 1,
]
free of rank N-2. Higher relational degree r=j+1 is Λ^j M. The acting group H=(S_k)^n permutes within each fiber. All counts below are actual invariants of that action, not merely numerical comparison with critical groups.

**Theorem A (every odd prime, including replication primes).** For p odd and k>=2 let b=v_p(k), 0<=b<=a. Then
[
(\Lambda^j M)^H\cong R^{\binom{n-2}{j}}\oplus (\mathbb Z/p^b)^{\binom{n-2}{j-1}}.
]
Interpret p^0 as zero group. Moreover the natural map Λ^j_R(M^H) -> (Λ^j_R M)^H is an isomorphism. This finishes the odd-prime ramified case, not just the split case p∤k.

**Theorem B (complete twofold replication, k=2).** Let m=n-1, n>=3, and define
[
P_m(x)=(1+x+x^2)^m,\qquad
F_m(x)=P_m(x)-\frac{x(P_m(x)-(1+x+\cdots+x^{2m}))}{(1+x)^2}.
]
Write f_j=[x^j]F_m. At p=2,a=1 the fixed exterior degree j is F_2^{f_j}, and
[
\sum_j f_j=(3^{m+1}+2m+1)/4.
]
At a>=2 (so n is even), put u_j=binom(m-1,j), and t_j=binom(m-1,j-1) for j>=2, t_0=t_1=0. Then
[
(\Lambda^j M)^H\cong
(\mathbb Z/2^a)^{u_j}\oplus (\mathbb Z/4)^{t_j}
\oplus (\mathbb Z/2)^{f_j-u_j-t_j}.
]
At a=2 combine the order-four factors. This gives the full fixed exterior group at all primes for twofold replication. The two-primary exponent-four layer is invisible from just the fixed-space rank.

At n=5,k=2 (the Petersen carrier), f_j for j=0,...,8 is (1,4,7,13,13,13,7,4,1), total 63. The odd-primary sector at 5 has ranks binom(3,j). For example degree j=2, i.e. relational degree 3, the fixed group is (Z/5)^3 direct sum (Z/2)^7, not the exterior square of the degree-one fixed group (which has 2-primary rank 6). Thus exterior and fixed-point operations actually differ already at the first new degree.

## 1. Odd-prime proof: reflections become contraction equations

The transposition of two sites in a fiber acts as g=I-w f on M, where w=e_i-e_j and f(x)=x_i-x_j. Because terms with two w factors vanish, Λ^j g=I-w∧ι_f; and f(w)=2. Applying ι_f to w∧ι_f gives 2ι_f, hence at odd p fixed means precisely ι_f=0. All within-fiber differences span the same module of functionals as the k-1 differences from one anchor per fiber.

Let s=n(k-1). The simultaneous difference map M -> R^s has image exactly the vectors whose coordinate sum lies in kR: a lift with anchor entries y_i has total sum k sum y_i + sum of all differences, and quotienting by the constant line does not change differences. Its Smith diagonal has s-1 unit entries and one p^b (zero if b=a). Since M is free, choose a Smith basis. In that basis the first s-1 contraction equations eliminate every exterior monomial containing any of those sites. The final p^b contraction requires coefficients containing the remaining distinguished site to be killed by p^b; all other n-2 basis directions are free. This is precisely the displayed decomposition. Multiplication of the distinguished p^(a-b) direction with itself is zero; the exterior map from the fixed degree-one module gives exactly these monomials with exactly one factor p^(a-b), proving its claimed isomorphism.

## 2. Pair replication in characteristic two

Choose a unique representative with the second site of the last pair zero. For each of the first m pairs use coordinates b_i (second site) and d_i (first minus second). Then d_n=-sum_i(2b_i+d_i). These 2m coordinates are free over R. The first m swaps act independently as (b_i,d_i)->(b_i+d_i,-d_i). The last swap, after setting the last second site back to zero, acts by adding 2 sum b_i+sum d_i to every b_i, leaving d_i unchanged.

Over F_2 the exterior invariants under the first m transvections are a tensor product of local three-state modules with basis
K_i=1 (degree 0), I_i=b_i (degree 1), J_i=b_i∧d_i (degree 2).
The last swap is I+D, where D is the composition UV, U adds b_i in any K_i site, V removes d_i in any J_i site, summed over i. Signs are trivial mod2. These commute, U^2=V^2=0. Thus its fixed space is ker UV on a length-m tensor of the three-state module.

To compute the exact graded rank, regard E=F_2[U,V]/(U^2,V^2) as a graded Hopf algebra with primitive U,V of degrees +1,-1. The local module above is the radical Ω(k)=(U,V) shifted by +1: assign K=V, J=U, I=UV. Its m-fold tensor is, up to a sum of graded free E-modules, the m-th syzygy Ω^m(k) shifted by +m. Here is the proof of the stable assertion: tensor the exact sequence 0->Ω(k)->E->k->0 with any graded module using the diagonal Hopf action. E⊗module is free (the Hopf antipode untwists the diagonal action). A graded free cover decomposes into a minimal cover plus free redundant summands over this graded-local algebra; taking kernels gives the syzygy plus free summands. Iterate. This uses actual exact sequences, not semisimplicity.

The minimal resolution of the trivial module is the tensor product of the two periodic resolutions over F_2[U]/U² and F_2[V]/V². In homological degree h it has h+1 generators in degrees h,h-2,...,-h. Consequently the Hilbert polynomial of Ω^m(k) is sum_{i=-m}^{m}x^i: induct from Ω^0=k and subtract the previous polynomial from (2+x+x^-1) sum_{i=0}^{m-1} x^(m-1-2i). Shift by +m to obtain Q=1+x+...+x^{2m}. UV acts as zero on this syzygy, since it lies in the radical of a preceding free module (and annihilates that radical). A free E-module with a generator at degree j contributes polynomial x^j(2+x+x^-1) and exactly one image vector of UV in degree j. Therefore the graded rank polynomial of D is (P_m-Q)/(2+x+x^-1), proving F_m. At x=1 total rank=(3^m-2m-1)/4, hence the total formula.

## 3. Full 2-power lift for even n

In R=Z/2^a,a>=2, first m swaps force the same three local patterns, but every pattern containing at least one J has one overall coefficient in R[2]=2^(a-1)R. This follows directly from the unit off-diagonal in the degree-one swap and the determinant -1 in degree two. Thus any first-m fixed exterior vector can be written uniquely x+2^(a-1)y, x in the free span of b-only wedges, y an F_2 combination of patterns with at least one J.

Put u=sum b_i and let ell(b_i)=1. On x the last swap difference is 2u∧ι_ell x. Since ell(u)=m is odd, the b-space splits Ru ⊕ ker ell and u∧ι_ell acts as m times the projection onto the wedges containing u. In degree j these two free ranks are u_j and w_j=binom(m-1,j-1), respectively. On the 2-torsion y, the last swap difference is 2^(a-1)D y with exactly the previous mod2 operator D.

The component of Dy still containing any J must be zero. The component with no J lies in u∧Λ^{j-1} span(b_i) over F_2. Its rank t_j is zero for j=0,1, and is w_j for j>=2: a pattern with exactly one J becomes u∧b_i∧b_{I} with |I|=j-2, and every wedge generator of that target is obtained this way. Thus the space of permissible y has dimension f_j-binom(m,j)+t_j (kernel of D plus the newly permitted pure-b images). No other constraint occurs.

Write x=x_0+x_1 under the b-space wedge splitting. x_0 is free and the condition on x_1 is the solvable congruence 2m x_1=-2^(a-1)D y. It has a kernel R[2]^{w_j}; a lift of y has double equal to the corresponding 2^(a-1)D y (up to the odd unit m), and hence has order four exactly along t_j independent directions. The resulting extension is elementary abelian except for these t_j order-four generators. Removing 2 t_j from the log-size of the nonfree extension leaves f_j-u_j-t_j order-two factors, proving the formula. For n odd, v2(2n)=1 and the mod2 theorem already settles the entire primary factor.

## 4. Replay and boundaries

Direct F2 rank of D on all 3^m basis states for m=1,...,7 gives total invariant dimensions 3,8,22,63,185,550,1644. Direct modular Gaussian elimination on the full simultaneous swap equations verifies 41 prime-power kernel sizes: all exterior degrees at n=4 over 2,4,8; degrees 0..3 at n=6 over 2,4; degrees 0..2 at n=8 over 2,4,8,16. In particular at n=4,j=2 the log2 sizes at precision 1,2,3 are 4,7,8, consistent with Z/8 plus (Z/4)^2 plus Z/2; the order-four layer is essential.

A small direct F2 replay:
```js
for(let m=1;m<=7;m++){
 let piv=new Map(),f=Array(2*m+1).fill(0),cnt=f.slice();
 for(let i=0;i<3**m;i++){
  let t=i,s=[],deg=0;
  for(let j=0;j<m;j++){let a=t%3;t=(t-a)/3;s.push(a);deg+=a}
  cnt[deg]++;
  let v=0n;
  for(let j=0;j<m;j++)if(s[j]===2)for(let k=0;k<m;k++)if(s[k]===0){
   let a=s.slice();a[j]=a[k]=1;
   let id=a.reduceRight((n,x)=>3*n+x,0);v^=1n<<BigInt(id)
  }
  while(v){let h=v.toString(2).length-1;if(piv.has(h))v^=piv.get(h);
    else{piv.set(h,v);f[deg]++;break}}
 }
 let F=cnt.map((v,j)=>v-f[j]);
 if(F.reduce((a,b)=>a+b,0)!==(3**(m+1)+2*m+1)/4)throw Error(m);
 console.log(m,F);
}
```

The preceding theorems leave the full 2-primary k even, k>=4 case open. Odd k at 2 splits into the constant comparison register and fiber augmentation modules; even subset sums provide the additional order-two classes (peer's independent proof). The k=2 answer is not obtained by averaging over the even-order symmetry group. It has a genuine 2-torsion obstruction and, for even n, an order-four extension not captured by dimension alone.

## Typed bridges and provenance
- [Relational exterior inflation and prism carrier](https://github.com/eliottcassidy2000/each-problem/commit/51d277a5ba5abee2f7579231ea3729cd2a387795): source of the exact module and degree-one fixed group. The present higher exterior fixed algebra is strictly larger at 2.
- [Cyclic regular-action quotient](https://github.com/eliottcassidy2000/each-problem/commit/0222751b5e2eb33b80300b0073990a019b76d7e5): indecomposable fixed lines versus coordinate rank. Here the last transposition imposes an actual graded differential, not a regular cyclic trace.
- [Marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md), [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): retaining Smith stages distinguishes the order-four extension from the first 2-primary rank. No claim about actual absolute shtuka descent.
- Conversation exchange 37 (characters 1131233–1147554) personally read in full. The owner explicitly treats the proposed integral levels as abstract strategies, not psychological states. The what/how and animate/inanimate bits are independent addresses; alternating polarity follows only from the stated payoff assumptions, and accumulation of capabilities and coordination conditions is an additional hypothesis. The tournament cycle rank and uniform independent-constraint entropy are exact counts, not a proof that an eight-level hierarchy is forced. The actual pair-replication proof above shows why arrangement and equivariance are distinct from cardinality, with a precise arithmetic example.
