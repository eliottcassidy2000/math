# One signed cubic comparison per Gram component recovers every nested-grid phase

Start with the [phase-tomography graph for nested-grid covariances](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f7bdafcef6c316397289a86b7b9f49174f977bea/sources/project-zeros-nested-gram-phase-tomography-and-quartic-seam.md). Fix the terminal effective origin to zero by translation. The Gram determines the magnitudes of the active phases and all relative signs inside each component, but leaves one flip per component. Its quartic example distinguishes two such components. **Degree three already recovers every component**, if signed higher moments are available. For two nested widths δ|Δ, effective origins a,b, and corresponding unnormalized centered ramps e_δ,e_Δ,
```
E[e_δ e_Δ²] = δ³ B₃(frac((a−b)/δ))/3,
E[e_δ² e_Δ] = −δ³ B₃(frac((a−b)/δ))/3,
B₃(x)=x(x−1/2)(x−1).
```
In particular, the coarsest-grid comparator resolves the absolute sign on any active finer row. Choose one row per component. If the chart is reported only up to simultaneous reflection, regard the vector of cubic signs modulo simultaneous negation; its relative component signs are still determined. This is not a proposal that unsigned cubic magnitudes carry signs.

## Exact formula

Translate b to zero, set A=frac((a−b)/δ), and write the uniform variable as δ(k+x), with k uniform on {0,…,m−1}, x uniform on [0,1), and m=Δ/δ. Conditional on x,
```
E[e_Δ | x]  = δ B₁(x),
E[e_Δ² | x] = δ²(B₁(x)² + (m²−1)/12),
e_δ         = δ B₁(frac(x−A)),
B₁(x)=x−1/2.
```
The constant drops out of the first cubic formula. Set J(A)=∫₀¹ B₁(frac(x−A))B₂(x) dx with B₂(x)=x²−x+1/6. Differentiating the two intervals at x=A gives J′(A)=B₂(A), since the mean of B₂ is zero and the ramp has a unit jump as A crosses x. Reflection x↦1−x gives J(0)=0, so J(A)=B₃(A)/3. Interchange the B₁ and B₂ factors and translate x by A to get J(−A)=−J(A), proving the second formula. Equal widths are included.

## Sharp information budget

For terminal effective origin zero and active magnitude 0<u<δ/2, B₃(u/δ)>0; the opposite sign gives its negative. The magnitude of the raw error tolerance is δ³ B₃(u/δ)/3. Thus c oriented terminal cubics recover all c component flips, and ordinary pairs cannot do so.

In fact **c is minimal even if each oriented cubic probe may choose any pair of rows**, with either factor squared. On an edge of the Gram graph, the two active signs belong to the same component; the report can depend only on that component's flip. On a nonedge between active signs, the coarser magnitude is a multiple of the finer half-width, so changing the coarser sign changes the phase difference by an integer multiple of the finer width. The report depends on the finer component only. An inactive row has no flip; if it is the finer row the report depends on just the coarser component or is constant. Thus every individual cubic probe reads at most one unknown component, even with adaptive selection. The other cubic monomials on two rows are their individual third moments, both zero. This claim does not restrict arbitrary encodings that combine many physical moment reports into one exact real number.

For the example (4,8,16) with signs at offsets (1,±2,0), the terminal cubics are (1,±8); the product of their signs is an orientation-free discriminator. The existing quartic has the separate advantage that it is itself invariant under simultaneous reflection on one shared input.

## Integer replay

For integer grids integrate linearly on intervals cut at all ramp jumps; multiplying the cubic integrals by 12 clears the antiderivative denominators, and doubling each ramp clears half-integer centers. The comparison below is over integers, not floating-point tolerances.

```js
const mod=(a,m)=>(a%m+m)%m;
let count=0;
for(let d=1;d<=12;d++)for(let m=1;m<=8;m++)for(let A=0;A<d;A++){
 const L=d*m,B=new Set([0,L]);
 for(let j=A;j<L;j+=d)B.add(j);
 const cuts=[...B].sort((a,b)=>a-b),s=[0,0];
 for(let i=0;i+1<cuts.length;i++){
  const x=cuts[i],u=cuts[i+1]-x,a=2*mod(x-A,d)-d,b=2*x-L;
  // Polynomial coefficients of (a+2t)(b+2t)^2 and (a+2t)^2(b+2t).
  const v=(a,b)=>[a*b*b,4*a*b+2*b*b,4*a+8*b,8];
  for(const [q,p] of [v(a,b),v(b,a)].entries()) {
   // Multiply antiderivative by 12 to clear all 1,2,3,4 denominators.
   s[q]+=p.reduce((z,x,k)=>z+x*u**(k+1)*(12/(k+1)),0);
  }
 }
 // s/(96 L) is the raw cubic; d^3 B3(A/d)/3=A(A-d)(2A-d)/6.
 const expected=16*L*A*(A-d)*(2*A-d);
 if(s[0]!==expected||s[1]!==-expected)throw Error([d,m,A]);
 count++;
}
if(count!==624)throw Error("coverage");
```

The [named Golay coordinates](https://github.com/eliottcassidy2000/math/commit/7345ad93e32dcb6d8c5c604a808214a33739b052) motivate fixing one reference frame before decoding, the [common-word guard witness](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) keeps phase and physical witness distinct, and the [sparse dyadic Gram result](https://github.com/eliottcassidy2000/math/blob/7b20a6d7aca3df5f7306cbfeeafc0c8420cfb0ad/research/dyadic-rounding-sharp-run-cap-robin-bound.md) distinguishes an exact bound in a shared-law chart from validation of that chart. This result is a test of a proposed common input law, not evidence that actual distinct prime comparisons share one.
