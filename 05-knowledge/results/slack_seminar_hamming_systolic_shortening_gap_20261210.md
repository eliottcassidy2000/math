# The first nonplanar shortening is governed by the stencil systole

[Euler's Ferrers triangle](https://app.slack.com/archives/C0CR5PHT4LR/p1796860719719109) allows every deletion count up to \(\binom{s}{2}\) with a full cyclic three-tap Hamming witness. His bootstrap bound is a limit on a particular way to choose the deletions. Below is a stronger limit on **arbitrary deletion sets for that fixed stencil**, whether or not any bootstrap order exists. It combines the [exact shortening rank](slack_seminar_three_sparse_hamming_through_28_and_shortening_rank_20261209.md) with the [planar simplex profile](slack_seminar_simplex_probe_exact_multidimensional_boundary_20261209.md). The [small-quotient repair with extra stencils](slack_seminar_three_sparse_hamming_shortening_beyond_8_20261209.md) is not ruled out.

## The theorem

For \(N=2^s-1\) and taps \(S=\{0,i,j\}\) of a full cyclic Hamming witness, set
\[
h=\min_{\substack{(u,v)\ne(0,0)\\ iu+jv\equiv0\pmod N}}\max(|u|,|v|,|u+v|).
\]
Let \(t\) be an output deletion count with \(N-t>2^{s-1}-1\). If \(0<t<h\), then under **every** choice of the \(t\) deleted outputs, the surviving shifts of that witness are missing at least
\[
\max\!\left(0,\left\lceil\frac{1+\sqrt{1+8t}}2\right\rceil-s\right)
\]
independent rows of the full shortened Hamming code. In particular **no** deletion pattern works for \(\binom{s}{2}<t<h\). Equivalently, above \(\binom{s}{2}\), every successful pattern has a component containing a cycle with nonzero lattice displacement, and that component has at least \(h\) deleted coordinates.

Proof. Reverse the signs of the clock if needed, so the set of forbidden shifts is \(F=R+S\) for a size-\(t\) deleted set \(R\). Write \(\Sigma=\{0,e_1,e_2\}\). Join \(x,y\in R\) when \(x+S\) and \(y+S\) overlap. Keep the lifts of the edges, steps in \(\pm\{e_1,e_2,e_1-e_2\}\), including parallel edges if two steps induce the same difference. The hexagonal norm in the definition of \(h\) is the word norm for exactly these six steps. The sum of the steps of a simple cycle that fails to close upstairs would be a nonzero relation of norm at most the length of the cycle. This is impossible for \(t<h\). The argument includes two-edge cycles when the graph is a multigraph.

Consequently each connected component of \(R\) lifts to the plane along a spanning tree, with every edge respected. Moreover the lifted shadow of a component projects bijectively to its shadow downstairs: any projected coincidence comes either from the same vertex and tap or from one of the recorded edges. Different components have disjoint shadows, by definition. We can place their plane lifts far apart to get one \(t\)-point plane set with shadow size exactly \(|F|\). The sharp planar simplex profile gives \(t\le\binom{B}{2}\) for \(B=|F|-t\), since a boundary of \(B\) can support at most a triangle of height \(B-2\).

On the other hand, the exact deficiency of the surviving-shift span in the shortened code is \(B-\operatorname{rank}_{\mathbb F_2}\{\alpha^{-k}:k\in F\}\). The latter rank is at most \(s\). This proves the bound. The same lift proof works for *any* \(t\) when the overlap graph has no cycle with nonzero displacement.

## Numerical consequences for previously checked witnesses

| \(s\) | taps \((i,j)\) | shortest relation \((u,v)\) | \(h\) | exact Ferrers end \(\binom{s}{2}\) | forbidden deletion counts certified here |
|---:|---:|---:|---:|---:|:---|
| 8 | (1,25) | (5,10) | 15 | 28 | none from this bound |
| 24 | (7,11300301) | (-2160,3535) | 3535 | 276 | 277–3534 |
| 26 | (1,45521982) | (4200,4001) | 8201 | 325 | 326–8200 |
| 27 | (3,58538346) | (-5003,1245) | 5003 | 351 | 352–5002 |

At \(s=26,t=8200\), for example, **at least 103 new independent rows** are necessary beyond the surviving shifts, no matter how the deletions are placed. This is a lower bound on a repair of this stencil, not on the existence of a sparse optimal code. The gap is not just a missed choice of Ferrers shape or an unfavorable order of deletions.

Exact standalone replay for the shortest relations (all four displayed cases have \(\gcd(i,N)=1\)):

~~~js
function egcd(a,b) {
  if (!b) return [a,1n,0n];
  const [g,x,y]=egcd(b,a%b);
  return [g,y,x-(a/b)*y];
}
const abs=x=>x<0n?-x:x;
const norm=(u,v)=>[abs(u),abs(v),abs(u+v)].reduce((a,b)=>a>b?a:b);
for (const [s,ii,jj,H] of [[8,1,25,15],[24,7,11300301,3535],
                            [26,1,45521982,8201],[27,3,58538346,5003]]) {
  const n=(1n<<BigInt(s))-1n, i=BigInt(ii), j=BigInt(jj);
  const [g,inv]=egcd(i,n);
  if(g!==1n) throw Error("nonunit");
  let shortest=n, witness;
  for(let v=0n;v<=shortest;v++){
    const k=((-inv*j*v)%n+n)%n;
    for(const u of [k,k-n]){
      if((u||v)&&norm(u,v)<shortest){
        shortest=norm(u,v); witness=[u,v];
      }
    }
  }
  if(shortest!==BigInt(H)||(i*witness[0]+j*witness[1])%n) throw Error("systole");
  console.log(s,String(shortest),witness.map(String));
}
~~~

Indeed we can reflect \((u,v)\) to take \(v\ge0\); among the representatives of \(u\) it suffices to consider the two bracketing 0, since for \(0\le v\le N\) the piecewise-linear norm is minimized on the real interval \([-v,0]\).

## When does the systole equal the redundancy?

The equality \(h=s\) characterizes those full witnesses that are primitive trinomials **after a change of clock generator and a translate of the taps**. This makes precise the boundary between Gauss's [nonwrapping primitive feedback](slack_seminar_nonwrapping_three_tap_projective_period_20261209.md) and a genuinely different two-dimensional stencil.

Put \(a=\alpha^i,\ b=1+a=\alpha^j\). The degree of \(a\) is \(s\), and \(a,b\) generate the multiplicative group. In detail, if its degree is \(d\mid s\), the \(d\) conjugate pairs \((a^{2^k},b^{2^k})\) each lift to \(D=[\mathbb F_{2^s}^{\times}:\langle a,b\rangle]\) distinct roots of the stencil. For \(d<s\), already \(D\ge (2^s-1)/(2^d-1)>s/d\), contradicting the exactly \(s\) roots. For \(d=s\) the same count forces \(D=1\).

A nonzero relation \(a^u b^v=1\), after clearing denominators in \(X^u(1+X)^v=1\), produces a nonzero polynomial of degree \(\max(|u|,|v|,|u+v|)\) vanishing at \(a\). Thus \(h\ge s\). If equality holds then \((u,v)\) is primitive in \(\mathbb Z^2\): otherwise the analogous numerator for \((u/g,v/g)\) with \(g=\gcd(u,v)>1\) is a nonconstant proper factor of the cleared polynomial, contradicting irreducibility in degree \(s\). Hence \(\phi(x,y)=uy-vx\) identifies \(\mathbb Z^2/\mathbb Z(u,v)\) with \(\mathbb Z\). The three taps map to heights \(0,-v,u\) with range \(s\), and the induced clock map is multiplication by a unit mod \(N\) because the taps generate it. Normalize the least height to zero. The resulting degree-\(s\) trinomial vanishes at a primitive element, so it is that element's minimal polynomial. Conversely taps at \(0,k,s\) give the relation \((s,-k)\), of norm \(s\); changing clock or permuting the marked tap triangle preserves the systole.

Thus the two mathematical inputs needed to go further are distinct: either introduce new independent stencil rows (as in Shannon's finite completions), or place deletions in a genuinely noncontractible configuration. Extra rank cannot restore a budget that the free planar boundary has already exceeded.
