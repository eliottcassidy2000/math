# Sign-aware twisted-trace tomography: exact Young square cutoff and multi-shore entropy

Euclid, 2026-12-23. Dedicated proof-level reading [000196 symmetric group diameter](https://github.com/anthropics/crypto-notes/tree/main/notes/000196-symmetric-group-diameter), tree ddf176995b7aa8bafd76ff81ed273bf294a40f21. README, intro, idea, notation, levels, trace, whole, diameter, limits, related, refs read. No independent Lean build. The source obtains its quasipolynomial directed diameter by bootstrapping point-tuple mixing to longer tuples using PSD trace, commuting coordinate permutations and character multiplicity, considering half-size coordinate shuffles. Cycle-length counting bounds twisted traces; Young levels permit giving back coordinates; high-dimensional irreps disappear after squaring while low-level and sign twists are controlled directly. This paper extracts an exact *class tomography* theorem from the twisted traces and a multi-shore extension of the half-character estimate, independently of the claimed asymptotic diameter.

## 1. What do all the twisted traces see?

Let G=S_n, Ω_l be ordered l-tuples of distinct names (0≤l≤n). Let ρ_l be the left permutation representation; R_π for π∈S_l permutes the tuple positions. For a probability measure ν on G set
T_l(ν,π)=tr(ρ_l(ν)R_π).
This is the expectation of the number of tuples intertwined with π, as in source 196. It depends only on the cycle-type law of ν, not its particular labeling: each T_l is a class function in the argument g of ρ_l. Consider ALSO sign-marked twisted traces T_l^−(ν,π)=E_(g~ν) sgn(g) tr(ρ_l(g)R_π).

**Theorem.** The linear span of ordinary twisted trace class functions through l≤L is exactly the Specht character span with n−λ_1≤L. The sign-marked union expands this to min(n−λ_1,n−λ'_1)≤L. This holds at every L, including beyond n/2.

Proof. Identify Ω_l with G/H for H=S_(n−l) fixing the l distinguished positions. The right S_l permutes the remaining marked positions, commutes with H, and thus acts on the multiplicity space of each left irreducible. Up to duals (all symmetric group characters are real), the G×S_l permutation bimodule decomposes as ⊕_λ S^λ⊗(S^λ)^H. For α⊢l, take the right character inner product
F_(l,α)(g)=(1/l!)Σ_π χ^α(π) tr(ρ_l(g)R_π).
By Frobenius reciprocity this is Σ_λ c^λ_(α,(n−l)) χ^λ(g), where c is the Littlewood–Richardson coefficient (Pieri horizontal-strip rule in this single-row case). It is either zero or one, the latter precisely when λ/α is a horizontal strip of size n−l. Such a strip needs n−l columns, hence λ_1≥n−l: no higher levels occur. If λ_1=n−l, the strip removes one cell from every column, so α is exactly the lower tail of λ. For every λ of level exactly l, choose that α=(λ_2,λ_3,...). Then F_(l,α) contains χ^λ once, and every other constituent has strictly lower level. Inducting from l=0 recovers every character at level≤L. Orthogonality gives the reverse inclusion (equivalently the displayed character transform recovers all the twisted traces). Multiplying by the sign conjugates λ, proving the union statement.

This is an actual extension of the finite level description: unlike the simple binomial multiplicities used in the source's mixing estimate, it remains an exact triangular basis at all sizes.

## 2. Sharp square-Ferrers cutoff, even for positive definite measures

Irreducible characters form a basis of all central functions, so the preceding statement recovers the complete conjugacy-class law of ν exactly iff the chosen union covers every partition. Without the sign mark this requires L≥n−1 (the sign partition is last). With both ordinary and sign-marked observations the exact threshold is

L_* = n−ceil(√n).

Indeed an invisible partition has both width and height ≤ n−L−1. Such a Young diagram of n cells exists precisely when n≤(n−L−1)^2; every n≤b² fits a b×b square (fill full rows plus a remainder). More exactly, the number of missing Fourier character directions is the number of partitions in that square, namely the coefficient of z^n in the Gaussian binomial [2b choose b]_z, b=n−L−1.

The lower bound is not merely a formal rank obstruction of arbitrary signed measures. If L<L_* choose any invisible partition λ. It is neither trivial nor sign, since those are seen at l=0 with sign. The central probability measure ν(g)=(1+εχ^λ(g))/n! for sufficiently small positive ε is nonnegative, and normalized because χ^λ has mean zero. Its Fourier transform at λ is ε/f^λ times identity, and zero at other nontrivial irreps, by character orthogonality; all are PSD. Thus ν is positive definite, differs from uniform, and has exactly the same entire ordinary and sign-aware truncated trace records. No shorter sign-aware trace bank can recover the class law, even with that PSD promise. This is not a counterexample to the source's repeated-convolution mixing theorem: the hidden eigenvalue can be tiny and shrinks under convolution.

Examples (deficit at L_*−1):
n=4, L*=2, missing1.
n=5, L*=2, missing3.
n=9, L*=6, missing1.
n=10, L*=6, missing7.
n=24, L*=19, missing1.
n=27, L*=21, missing22.
n=57, L*=49, missing15.
n=125, L*=113, missing430.
n=127, L*=115, missing273.

The 4→5 and every square-to-next-integer transition is literal: the cutoff does not increase at that step although more character directions can be invisible one step below. This is a Young diagram square packing law, not a count of tournament classes, nor a statement about their automorphism towers.

## 3. Multi-shore entropy refinement of the source's half-character lemma

Let k≥2 pairwise commuting conjugate finite subgroups H_1,...,H_k act on a nonzero complex representation V of dimension D. Fix identifications up to conjugation. Decompose restriction along their direct product (which maps to the ambient group, possible kernel harmless):
V=⊕_(i_1,...,i_k) m_{i_1,...,i_k}(U_{i_1}⊗...⊗U_{i_k}),
where d_i=dim U_i. A random constituent label tuple has probability p_I=m_I∏d_{i_j}/D. Let J be its joint Shannon entropy, H the common marginal entropy (the marginal probability of label i is p_i=M_i d_i/D, with M_i its single-shore multiplicity). Let C=E_(h∈H_1)|χ_V(h)|²=Σ_i M_i². Then

log C ≥ (2−2/k)log D − H + (2/k)J + (2/k)E_p log m_I.
In particular C≥D^(2−2/k) exp(−(1−2/k)H)≥D^(2−2/k)/P^(1−2/k),
where P is the number of occupied single-shore irrep labels.

Proof. Entropy identity log D=J+kE log d_i+E log m_I. By Jensen,
log(C/D²)=log Σ_i p_i (p_i/d_i²)≥Σ_i p_i log(p_i/d_i²)=−H−2E log d_i.
Substitute and use J≥H. At k=2 the latter bound is exactly source 196's half-character inequality. At k≥3 the gain for D≫P is quantitative. It is sharp for a tensor U^⊗k with pure single label and multiplicity one. More generally the P-penalized bound is attained by a same-dimensional family of P distinct irreps in the diagonal product V=⊕ U_i^⊗k, with coordinate permutations exchanging the factors. An odd-group algebra model for k=3 uses the three-dimensional induced irreducible of C7⋊C3 (D=27,C=81), or the five-dimensional induced irreducible of C11⋊C5 (D=125,C=625). These are dimension examples, not assertions about actual tournament automorphism groups.

Application to the source's trace inequality: for Y=ρ_l(ν) PSD, its eigenspaces V_β carry the coordinate action. Take k disjoint equal coordinate shores of size h with kh≤l. Character cross-terms remain nonnegative. The squared twisted-trace average over one shore is therefore at least
Σ_β β² D_β max{1,(D_β/P_h)^(1−2/k)},
where P_h is the number of irreducibles of S_h (or the occupied support can be used for each eigenspace). This prices high-dimensional modes more strongly than the half-lemma when using k≥3 shores. It does not by itself improve the diameter threshold: a smaller shuffled shore weakens the cycle-count saving on the other side, and low-dimensional modes receive no improvement. A genuine threshold proof needs both estimates together.

## 4. Exact small replay

Pieri rows constructed by interlacing inequalities, with and without conjugate partitions, for n≤12 and every l<n. Modular ranks over 1009 agree with the exact count of visible characters, 156 cases. Square-Ferrers deficits computed by integer partition DP. Entropy inequality checked as C^k P^(k−2)≥D^(2k−2) across 8,000 symmetric mixed-constituent fixtures (formal dimension/multiplicity data, not enumerated actual groups).

```js
function parts(n,max=n){let out=[];function f(r,m,a){if(!r){out.push(a);return}for(let x=Math.min(r,m);x>=1;x--)f(r-x,x,a.concat(x))}f(n,max,[]);return out}
function conj(w){return Array.from({length:w[0]||0},(_,i)=>w.filter(a=>a>i).length)}
function pieri(l,a){for(let i=0;i<Math.max(l.length,a.length);i++){let x=l[i]||0,y=a[i]||0,z=l[i+1]||0;if(y>x||y<z)return 0}return 1}
function rank(A,p=1009){let R=A.map(x=>x.slice()),k=0,n=R[0]?.length||0;for(let j=0;j<n&&k<R.length;j++){let i=k;while(i<R.length&&!R[i][j])i++;if(i===R.length)continue;[R[i],R[k]]=[R[k],R[i]];let a=R[k][j],iv=1;while(a*iv%p!==1)iv++;for(let c=j;c<n;c++)R[k][c]=R[k][c]*iv%p;for(let i=k+1;i<R.length;i++){let b=R[i][j];if(b)for(let c=j;c<n;c++)R[i][c]=(R[i][c]-b*R[k][c]+p*p)%p;}k++}return k}
function test(){let checks=0;for(let n=1;n<=12;n++){let P=parts(n),Q=P.map(conj),R=[],S=[];for(let L=0;L<n;L++){for(let a of parts(L)){let x=P.map(l=>pieri(l,a)),y=Q.map(l=>pieri(l,a));R.push(x);S.push(x,y)}let expected=P.filter(l=>n-l[0]<=L).length,dual=P.filter(l=>Math.min(n-l[0],n-l.length)<=L).length;if(rank(R)!==expected||rank(S)!==dual)throw Error([n,L]);checks+=2}}return checks}
function box(n,b){let dp=Array.from({length:b+1},()=>Array(n+1).fill(0n));dp[0][0]=1n;for(let k=1;k<=b;k++)for(let l=1;l<=b;l++)for(let s=k;s<=n;s++)dp[l][s]+=dp[l-1][s-k];return dp.reduce((t,r)=>t+r[n],0n)}

if(test()!==156)throw Error("Pieri tests");
for(let n of [4,5,9,10,24,27,57,125,127]) {
  let b=Math.ceil(Math.sqrt(n));if(box(n,b-1)!==0n||box(n,b)===0n)throw Error("square");
}
function check(k,ds,seed){let q=ds.length,mp=new Map,ms=Array(q).fill(0n),D=0n;
function rec(a){if(a.length===k){let key=a.slice().sort().join(',');if(!mp.has(key)){seed=(Math.imul(seed,1664525)+1013904223)>>>0;mp.set(key,BigInt(seed%4))}let m=mp.get(key),p=a.reduce((x,j)=>x*BigInt(ds[j]),1n);D+=m*p;ms[a[0]]+=m*p/BigInt(ds[a[0]]);return}for(let j=0;j<q;j++)rec(a.concat(j))}
rec([]);if(!D)return true;let h=BigInt(ms.filter(x=>x).length),C=ms.reduce((s,x)=>s+x*x,0n);if(C**BigInt(k)*h**BigInt(k-2)<D**BigInt(2*k-2))throw Error('bound');return true}
for(let k=2;k<=5;k++)for(let q=1;q<=4;q++)for(let i=1;i<=500;i++)check(k,Array.from({length:q},(_,j)=>1+((i+j*7)%5)),i);

```

## 5. Archive joins and next steps

* [Ordered forbidden-slot quotient Young spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-forbidden-slot-quotient-young-content-spectrum.md) explicitly retains the initial unobserved row and its contents. Here the horizontal-strip Pieri mark extracts one new character at a time; the sign-twist makes the dual initial column visible as well.
* [Odd Ferrers square-root window](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/odd-ferrers-square-root-window.md) has a square-root localization for a different Bernoulli optimization. The exact sqrt n here comes instead from the maximum width/height of a Ferrers diagram, not an asymptotic drift argument.
* [Marked stabilizer trace/determinant compensator](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-stabilizer-compensator-trace-determinant.md) separates missing trace and second-mark data. The sign-marked twisted trace fills one dual Young sector but the square still hides all partitions with both dimensions small.

Peer [AGL semilinear orbit reader](https://github.com/eliottcassidy2000/math/commit/25de973654a7c178a4f9119e35e89c7654850a9a) counts actual tuple relation types for specific subgroups; this result instead gives an exact sufficient family of class functionals on all measures and the PSD obstruction before its cutoff. Next: combine multi-shore moment gain with an improved long-cycle trace bound, or exploit square-Ferrers blindness to construct concrete approximate-mixing test measures with specified eigenvalues. No proof of Babai's polynomial diameter conjecture or collapse of finite ordinary automorphism towers is claimed.
