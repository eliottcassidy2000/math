# Square peg: optimal transverse strips, without graph parametrizations

For a fixed nonzero square, consider four continuous marked arcs crossing oriented strips at the four corners. The best possible *uniform normal width* in this certificate is exactly **h/√2**, where h is the common longitudinal half-length. The optimal strip directions turn by −45° at each successive counterclockwise corner, modulo reversing a strip. In particular the arcs need not be graphs, and the test ignores tangential backtracking. This is a local criterion, not a proof that every Jordan curve supplies a chart.

## Certificate and sharpness in a fixed chart

Write the counterclockwise corners as P_j = c + i^j w, j = 0,1,2,3 and w ≠ 0. Take unit tangent directions u_j = exp(iθ_j) and use the coordinates X_j(s_j) = P_j + u_j [t_j(s_j) + i n_j(s_j)] on continuous paths s_j ∈ [−1,1]. Suppose t_j(±1)=±h_j and |n_j|≤ε_j. One may additionally impose |t_j|≤h_j without loss when choosing a crossing subarc: stop at its first +h_j and start at the last preceding −h_j. No monotonicity of t_j is required.

The homogeneous space of displacements preserving the square equations (allowing scale zero) is z_j = a + i^j b with a,b complex. Equivalently, use the defect L with components E = X_2−X_1−X_3+X_0 and Q = X_3−X_0−i(X_1−X_0). Write the defect of the four positions as M t + N n, with M and N the four real tangent and normal columns. Assume M invertible (transversality) and set B = M⁻¹ N. Then a square configuration is exactly t+B n=0.

The uniform test is Σ_k |B_jk| ε_k ≤ h_j for all j. For strict inequalities, on the lower and upper faces s_j=−1,+1 the j-th component of t+B n is strictly negative and positive respectively. The cube face theorem (Poincaré–Miranda) gives a zero; equality follows by applying the strict argument with n replaced by (1−δ)n and taking a convergent subsequence of parameters as δ↓0. If the strips around two successive vertices are disjoint there is no zero-scale solution. For example, for common h, ε≤h/√2 and h≤s/8 where s is the model side, every recovered square has side at least s−√6 h.

If the test fails at row j, take four translated straight segments with t_k spanning [−h_k,h_k] and n_k = ε_k sign(B_jk) constant. A zero requires |t_j|=Σ_k |B_jk| ε_k>h_j. Thus the row test is sharp for conclusions drawn only from the independent normal bounds and the end-face crossings. This is a counterexample to a *matched four-arc certificate*, not to the existence of some square elsewhere on an enclosing curve.

## Optimizing the directions

For row j, the equation (t+B n)_j=0 can be written Re Σ_k c_k z_k=0, where c_k=(δ_jk−i B_jk) exp(−iθ_k). It vanishes on z_k=a+i^k b for every complex a,b, so Σc_k=Σi^k c_k=0. Subtract i^(j+2) times the first identity from the second. This cancels the opposite corner; the coefficient of c_j has magnitude 2, while each adjacent coefficient has magnitude √2. Therefore

    |B_(j,j−1)| + |B_(j,j+1)| ≥ √2 √(1+B_jj²),

with indices read modulo four. In particular every row norm is at least √2, and no transverse chart with common h can guarantee common ε>h/√2. Also a chart attaining equality in max row norm must have B_jj=B_(j,j+2)=0 for every j. Given c_j with j fixed, the two complex identities then uniquely determine the adjacent coefficients. For j=0 the two ratios are (−1+i)/2 and (−1−i)/2; cyclic shift gives the other rows. Matching their phases forces θ_(j+1)−θ_j = −π/4 modulo π for every j.

For attainment take θ=(0,−π/4,−π/2,−3π/4). The signed adjacency is

    √2 B = [[0,−1,0,−1],
            [1,0,−1,0],
            [0,1,0,−1],
            [1,0,1,0]].

The tangent columns are invertible: in a homogeneous square let z_j=a+i^j b; projecting to the four normals gives, after omitting harmless positive factors, Im(a+b), Re(a+i b)+Im(a+i b), Re(a−b), and Re(a−i b)−Im(a−i b). These vanish only for a=b=0 (write a=x+iy, b=p+iq: y=−q, x=p, then x+p−2q=0 and x+p+2q=0). This also explains why the optimal geometry uses the opposite corner differently from the adjacent pair: one linear combination eliminates the opposite slot exactly, and the optimizer has no diagonal or opposite response in any row. The maximum row norm is √2.

## Exact replay and references

The following JavaScript verifies the optimal signed adjacency using only small integers. The direction normalization factors for U are 1,√2,1,√2; clearing these in M C=√2 N yields the column factors 2,1,2,1 below.

```js
// Exact check of M C = sqrt(2) N in the optimal unit directions.
const L = [
  [1,0,-1,0,1,0,-1,0], [0,1,0,-1,0,1,0,-1],
  [-1,-1,0,1,0,0,1,0], [1,-1,-1,0,0,0,0,1]
];
const U = [[1,0],[1,-1],[0,-1],[-1,-1]];
const C = [[0,-1,0,-1],[1,0,-1,0],[0,1,0,-1],[1,0,1,0]];
function check(b){if(!b) throw new Error("certificate mismatch")}
function read(r,k,[x,y]){return r[2*k]*x+r[2*k+1]*y}
for(const r of L) for(let j=0;j<4;j++){
  const [x,y]=U[j];
  const a=U.reduce((s,v,k)=>s+read(r,k,v)*C[k][j],0);
  check(a===(j%2===0?2:1)*read(r,j,[-y,x]));
}
for(let j=0;j<4;j++) for(let k=0;k<4;k++){
  check(C[j].reduce((s,x,l)=>s+x*C[l][k],0)===(j===k?-2:0));
}
```

- [Prior affine-ball certificate](https://github.com/eliottcassidy2000/math/blob/99bf424dd5b0107273824beba774caa3f24cccf2/research/square-peg-transverse-four-arc-sharp-noise-threshold.md): a different perturbation model, charging tangential displacement as well. Its h/4 for a particular axis chart should not be read as a universal bound or compared without the changed hypotheses.
- [Compactness versus construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md): compactness finishes the boundary-equality case, but does not produce four marked passages.
- [Matschke, square peg on open classes](https://arxiv.org/abs/1001.0186) and [Greene and Lobb, square pegs between two graphs](https://ems.press/journals/cmh/articles/14299791): related sufficient conditions. Neither a fixed positive scale nor the four simultaneous strip crossings can just be assumed in the general Jordan case.
