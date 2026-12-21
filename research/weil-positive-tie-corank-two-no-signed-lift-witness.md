# Corank two is enough for a positive-tie failure invisible to all signed lifts

[Erdős's corank-one shortcut](https://github.com/eliottcassidy2000/math/blob/8c322c93f32b5a95517a639b1f714417f23ea977/research/erdos-positive-tie-corank-one-circuit-test.md) and [Shannon's exposing-matrix reduction](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) leave a sharp boundary question. Here are **five positive ties with an intended one-dimensional realization** and a four-dimensional intended kernel. All 32 signed-lift checks pass. The exposing matrix is positive semidefinite of corank two. No feasible lift has exactly one new Gram direction on the intended kernel, but there is a feasible lift with two. Thus individual surviving directions are insufficient, even at the optimal count for a hypothetical successful rank-one certificate.

## Data

Work on W=K⊕ℝh with K=ℝ⁴. Use columns
```
p=(1,−1,1,−1),    q=(−1,4,1,−4),   U=span(p,q),
J=p qᵀ−q pᵀ,     M=−68 P_(U⊥)+J
  =[ −49 −22  17 −14
     −28 −19 −14  −7
      13  −4 −49 −28
      −4 −23 −22 −19 ].
```
P_(U⊥) is the orthogonal projector. It has common denominator 68, since p,q are orthogonal of squared lengths 4,34. For i≤4 take z_i=e_i and k_i=M e_i; take z₅=e₁+e₂+e₃+e₄ and k₅=0. Compare displacements h+k_i+z_i and h+k_i−z_i, each from the same subject. Their images in the intended one-dimensional quotient are h, so all comparisons are positive ties. They give z_iᵀ A k_i+z_iᵀ x=0 for a candidate Gram with kernel block A and cross column x.

If dyadic participant lists are desired, write f_i=e_i−e_6 in the zero-sum space on six original labels, send the four basis vectors of K to 5f_i−i f₅ for i=1..4, and h to f₅. The intended scalar placement of originals 1 through 6 is (1,2,3,4,5,0). Multiply the comparison displacements by a common sufficiently small power of two and add the same strictly positive dyadic subject list, e.g. (1,1,1,1,1,3)/8. This makes legal lists, keeps the ties positive with distinct lists, and permits distinct representatives from their full supports. The Gram calculation is unchanged by the common scaling.

## Why exactly one new direction cannot witness failure

The circuit relation is z₅−Σ_(i≤4) z_i=0. The exposing matrix is −sym M=68 P_(U⊥). Thus any candidate PSD A is supported on U, and the first four equations force
```
x=−diag(A M)=−diag(A J).
```
Conversely those formulas give the equations, and extension to a PSD block on W requires exactly x∈im A.

If A=uuᵀ≠0, the range test would say that (uᵀJ)_i takes the same value at every coordinate where u_i≠0. Any nonzero u∈U has at least three nonzero coordinates, since the four restrictions to coordinate positions have distinct projective ratios. On the other hand a vector in U having three equal coordinates is zero: among three positions two have the same p-coordinate and distinct q-coordinates, forcing the q-coefficient zero; the third position then forces the p-coefficient zero. Since uᵀJ is in U and J is invertible on U, the range condition is impossible. In contrast, A=P_U has A J=J skew, hence x=0. Taking any positive h diagonal gives a feasible Gram of rank three. The failure therefore requires a mixture of two directions.

## The signed tests really all pass

Choosing the difference on all five ties leaves the z_i spanning K. If choosing a sum (and dividing by two) on a nonempty set of the first four ties and also on the fifth, subtract h from the other chosen sums; the test reduces to nonsingularity of the corresponding principal submatrix M_SS (the empty case uses only the original basis and h). If instead retaining z₅ while selecting sums on a nonempty S, it becomes the corresponding bordered principal minor with border ones and bottom right zero. Both types are nonzero for every nonempty S. The following exact replay checks the 30 integer minors; the remaining two signed patterns were handled directly.

```js
const p=[1n,-1n,1n,-1n], q=[-1n,4n,1n,-4n];
const M=p.map((x,i)=>p.map((y,j)=>-68n*BigInt(i===j)+17n*x*y+2n*q[i]*q[j]+x*q[j]-q[i]*y));
const det=A=>A.length===0?1n:A[0].reduce((z,x,j)=>z+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);
for(let s=1;s<16;s++){
 const ix=[0,1,2,3].filter(j=>s>>j&1), A=ix.map(i=>ix.map(j=>M[i][j]));
 const B=A.map(r=>[...r,1n]).concat([[...ix.map(()=>1n),0n]]);
 if(det(A)===0n || det(B)===0n)throw Error(s);
}
```

This is a concrete obstruction to replacing the residual PSD cone by scalar tests. The [dyadic Moore midpoint lower bound](https://github.com/eliottcassidy2000/math/blob/66b9fb505b4b2cf1e0c76bbe8de70f95b1e55fa8/research/weil-moore-midpoint-depth-seven-girth-obstruction.md) rules out one geometric encoding, not arbitrary sign choices; [Gilbreath's distributed apex gadgets](https://github.com/eliottcassidy2000/math/blob/18144a3df1122969c6bed271c494d94cfd7584df/research/erdos-gilbreath-one-bit-apex-inner-product-budget.md) likewise distinguish independent visible reads from coupled hidden information; and [the one-projector Moore decoder](https://github.com/eliottcassidy2000/math/blob/1692330dcdf5d2223b84202c47b376b2f262aaba/research/weil-moore-far-grid-one-clean-projector-rook-decoder.md) explicitly needs a clean sector. This construction does not rule out a 1,730-tie depth-six Moore solution.
