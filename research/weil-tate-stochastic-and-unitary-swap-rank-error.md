# Rank error controls label error for stochastic exchange, with a different sharp unitary law

[Erdős's classical swap bound](https://github.com/eliottcassidy2000/math/blob/b66796d70b3b6eda6341f4fd6635c143d775ef8c/research/erdos-tate-swap-classical-rectangle-rank-distance.md) found a factor-two relation for permutation matrices. That relation extends to *all* stochastic channels, not just reversible maps. It even relates the rank of an average channel to the success of the original randomized protocol. Unitaries have a different exact relation. These are intermediate models between a classical transcript and the unrestricted linear blocks in the [Tate manuscript](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex).

## Stochastic channel: exact factor two and all equality cases

Let S be the target permutation on D basis labels, P be any nonnegative column-stochastic matrix, and r=rank(P−S) over the reals. The mean label error on uniform inputs is 1−tr(A)/D for A=S^(-1)P. The matrix A is column-stochastic, so all its eigenvalues have modulus at most one (its induced column-sum norm is one). At most r eigenvalues of I−A are nonzero, counting algebraic multiplicities: the geometric zero multiplicity is D−r. Taking real parts in the trace gives

    mean label error = tr(I−A)/D <= 2r/D.

If equality holds, every nonzero eigenvalue of I−A must be 2. Thus A has spectrum in {1,-1}. Both eigenvalues are semisimple, since all powers of A have column-sum norm one and any nontrivial Jordan block would have unbounded powers. Consequently A²=I. For a nonnegative stochastic involution, e_i=A²e_i is a convex combination of the columns of A indexed by the support of Ae_i; each such column must equal e_i. Two such columns would violate invertibility, so every column of A is a unit basis vector. Equality therefore holds exactly for permutations consisting of fixed points and transpositions, relative to the target. In particular any integer r<=D/2 attains the factor-two bound by r disjoint swaps.

## Sharp randomized communication tradeoff at even dyadic budgets

For two N-label registers, D=N². Each fixed choice of random coins induces a deterministic transcript protocol, but its joint output need not be a permutation. Its average channel P is nevertheless stochastic. The rectangle success bound applies before averaging and the trace bound applies after averaging, so a worst-case c-bit cap implies

    r / N² >= (1 − min(1,2^(c/2)/N)) / 2,

where r is the rank of the *mean* output matrix minus the ideal swap. For N a power of two and c=2k, k<=log₂N, this is exact. Partition each label set into 2^k equal classes; exchange the class names. Within each class pair use inverse bijections for the two guesses. Relative to the true swap the resulting permutation is an involution with precisely one correct partner per input row, so both the rectangle and rank inequalities are equalities. Randomization cannot improve this rank tradeoff at those budgets. This does not translate block size into a classical bit count for arbitrary linear operations.

## Unitary channel: a sharp square-root change in the success rule

For a complex unitary U, read the output by measuring in the label basis. With V=S^(-1)U and r=rank(U−S), the mean probability of the correct label is (1/D)Σ |V_ii|². At least D−r eigenvalues of V are 1; the others are on the unit circle. Thus Re tr V>=D−2r, and Cauchy–Schwarz gives for r<=D/2

    mean label success >= (1−2r/D)².

This is sharp for every such r: take V=I−2Q, where Q projects onto r columns of the D×D unitary Fourier matrix. Every diagonal entry of Q is r/D. For r=1 and large D the label error approaches four times the relative rank error, unlike the stochastic factor two. This is a comparison under a basis-measurement rule, not a quantum communication lower bound.

The [tournament splice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0c09cb2bb8d7e8dbe7f0ab9057bd68d44b0c098b/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md) distinguishes exact-count recovery from linear register dimension. Here the additional requirement is quantitative: a probability-preserving channel or a unitary basis-readout model is what turns rank into a bound on a particular receiver's errors. Without such a model this does not establish the Tate exchange lemma or Chan–Pak coverage.

The exact replay below independently checks every half-half mixture of two deterministic maps on four labels, including all ten equality cases.

```js
function rank(A){
 A=A.map(r=>r.map(BigInt));const n=A.length;let i=0;
 for(let j=0;j<n&&i<n;j++){let k=i;while(k<n&&A[k][j]===0n)k++;if(k===n)continue;
 [A[i],A[k]]=[A[k],A[i]];for(let k=i+1;k<n;k++)if(A[k][j]){const b=A[k][j],a=A[i][j];for(let l=j;l<n;l++)A[k][l]=a*A[k][l]-b*A[i][l];}i++;}
 return i;
}
const d=4;let checks=0,sharp=0;
function col(x,j){return (x>>(2*j))&3;}
for(let x=0;x<256;x++)for(let y=0;y<256;y++){
 const M=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>2*+(i===j)-+(col(x,j)===i)-+(col(y,j)===i)));
 const r=rank(M),tr=M.reduce((s,row,i)=>s+row[i],0);if(tr>4*r)throw Error("trace bound");
 if(tr===4*r){sharp++;if(x!==y)throw Error("mixed equality");for(let j=0;j<4;j++)if(col(x,col(x,j))!==j)throw Error("not an involution");}
 checks++;
}
if(checks!==65536||sharp!==10)throw Error("replay");
```
