# Anchored Paley trace moments separate the three cubic splitting types

[The Frobenius-orbit norm read](https://github.com/eliottcassidy2000/math/blob/35144e034cded8088f1c139cb01d71476df91f16/research/euler-elliptic-paley-frobenius-orbit-norm-cuts.md) handles nonsplit cubics. The [split-branch Gram law](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md) gives the moments in one lane. All three lanes have closed formulas, with no averaging over primes.

Let q be odd, f a uniformly chosen monic squarefree cubic of the indicated splitting type over F_q, and S(f)=Σ_x χ(f(x)). Condition on f(0)≠0, and normalize the reference fiber at zero to split. The resulting trace is B(f)=−χ(f(0))S(f).

| Degree pattern of the cubic | Rational finite branch points | E[B] | E[B²] |
|---|---:|---:|---:|
| 1+1+1 | 3 | −(q+1)/(q−2) | q−3/(q−2) |
| 1+2 | 1 | −(q+1)/q | q−1/q |
| 3 | 0 | −1 | q |

In the split lane take q>3 so the reference can be unramified. The branch at infinity is not included in the rational counts in the table. Pooling squarefree monic cubics *before* conditioning gives the reference-normalized moments
```
E[B]   = −(q²−1)/(q²−q+1)
E[B²] = (q³−q²+2)/(q²−q+1).
```

## Translation removes the anchoring from the square

For a family fixed under x↦x+t with exactly r rational finite roots, translation changes neither S nor the splitting type. Among the q marked choices of t, q−r are admissible, and the sum of their normalized traces is −S². Consequently the second moment after conditioning is exactly the unconditioned E[S²], and E[B]=−E[S²]/(q−r). This argument requires no freeness of the translation action.

## The three unconditioned moments

1. For the split lane and x≠y, let h(u)=χ((x−u)(y−u)). Then Σh=−1, Σh²=q−2, Σh³=−1. The sum over unordered triples of distinct roots of the product of their h-values is (q−3)/2 by the third elementary symmetric identity. The diagonal is binom(q−1,3). Summing the q diagonal and q(q−1) off-diagonal terms and dividing by binom(q,3) gives q−3/(q−2).
2. For an irreducible cubic represented by α∈F_(q³) minus F_q, χ(f(x))=χ_(q³)(x−α) via the norm. Sum S² over all α∈F_(q³): diagonal contributes q(q³−1), and off-diagonal contributes −q(q−1). Removing α∈F_q removes zero because the odd extension character restricts to the base character and each translated complete sum vanishes. Each irreducible occurs three times, so its mean is q.
3. Over *all* monic cubics evaluations at distinct x,y are independent and uniform, since the linear and constant coefficients vary independently. Thus the sum of S² is q³(q−1). Repeated-root cubics have shape (x−r)²(x−s); the q(q−1) cases r≠s have S²=1, and triple roots have S=0. The squarefree mean is therefore q−1/q. The three family sizes are binom(q,3), q²(q−1)/2, q(q²−1)/3. Subtracting the split and irreducible contributions gives q−1/q in the mixed lane as well.

The character pair sum used above follows by completing the square and counting solutions of a difference-of-squares equation. Pool the lanes with weights proportional to (q−r) times their family sizes, not their unconditioned counts, for the displayed pooled laws.

The affine pencil Gram suggests computing the trace square; the Frobenius norm selects the correct extension lane; the marked grid-lock argument suggests fixing the named reference before conditioning rather than forgetting it. This is a vertical local distribution, not a statement about rational rank or a proof of BSD.

## Exact replay

Direct prime-field evaluation checks the formulas independently over every odd prime through 37.
```js
function test(q){
 const C=new Int8Array(q).fill(-1);C[0]=0;for(let x=1;x<q;x++)C[x*x%q]=1;
 let T=Array.from({length:4},()=>[0,0,0,0,0]);
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  let S=0, roots=0, squarefree=true;
  for(let x=0;x<q;x++){const s=((x+a)*x*x+b*x+c)%q;S+=C[s];if(!s){roots++;if(!((3*x*x+2*a*x+b)%q))squarefree=false;}}
  if(!squarefree)continue;
  for(let j of [roots,2]){const L=T[j];L[0]++;L[1]+=S*S;if(c){L[2]++;L[3]-=C[c]*S;L[4]+=S*S;}}
 }
 return T;
}
for(const q of [3,5,7,11,13,17,19,23,29,31,37]){
 const R=test(q),D=q*q-q+1;
 const [n,s,m,t,u]=R[2];if(n!==q*q*(q-1)||q*s!==n*(q*q-1)||
 m!==(q-1)*D||t*D!==-m*(q*q-1)||u*D!==m*(q**3-q*q+2))throw Error("pooled");
 for(const [r,x,y] of [[0,q,1],[1,q*q-1,q],[3,(q+1)*(q-3),q-2]]){
  const [n,s,m,t,u]=R[r];if(s*y!==n*x||u*y!==m*x||t*y*(q-r)!==-m*x)throw Error("lane");
 }
}
```
