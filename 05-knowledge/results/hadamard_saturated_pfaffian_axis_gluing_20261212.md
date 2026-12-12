# Axis charts glue a saturated Pfaffian stencil

The [one-chart gluing of several lines](kaczynski_pfaffian_stencil_q_plus_tail_and_five_pair_optimum_20261212.md) stops when the tail has q−1 variables: there is no spare node. A different gluing works at that boundary. For every even q>=4, **q²−1 nested physical charts suffice for 2(q−1) pair parameters**. The usual two full interpolating blocks cost q². Over F_4 this narrows the six-pair optimum to **14 or 15**, both for the nested model and the unrestricted multiaffine scalar-evaluation model.

## Three axes replace the four missing evaluations over F4

Split parameters into head y and tail x, each with n=q−1 coordinates. For each t in F_q put the tail on its diagonal (t,...,t), and take the head line z a_t through zero. Set a_0=(1,...,1), and for t≠0 set a_t=(t,1,...,1). Its product of direction coordinates is d_t=t for t≠0 and d_0=1. Summing over z on that line extracts d_t times the top head coefficient. Summing the top head coefficients over t extracts the top tail coefficient. Thus the full diagonal-line scheme wants weights 1/d_t on all its charts.

Retain only z≠0 on each head line. The omitted functional on the zero-head slice of the polynomial is
```
F(0,0) + sum_(t≠0) t^(-1) F(0,(t,...,t)).
```
Its restriction to a tail monomial is 1 for degree zero or one, and 0 from degrees two through q−1: for j>=1 use the sum of t^(j−1) over the nonzero field. Exactly the same moments come from the **sum of evaluations at the n unit axis vectors of the tail**, head still zero. The constant term survives because n is odd. So replace q missing evaluations with q−1 axial evaluations. This is exact on arbitrary multiaffine polynomials and transfers to physical paired spokes by [Euclid's exterior-word identity](https://github.com/eliottcassidy2000/math/commit/11f06781eb3b7dd1bd864932f44d86d91f177b53).

## A single bank serves every prefix

A head-only prefix uses the diagonal of the t=0 line and the zero head from any axis chart. If there are r<n tail parameters, retain r+1 distinct nonzero tail nodes t. Writing P(T)=product(T−t) over those nodes, the completed line weights would be 1/(t P'(t)). Their omitted evaluations combine by Lagrange interpolation to the single read F(0,0)/P(0). That zero prefix is the projection of any axial chart supported in an unread tail variable. The final rung uses all axes, as above. Thus there is no need to replace the physical bank to read the earlier rungs.

For the lower bound over F_4, a 13-point bank has a fiber of size at least four in any chosen coordinate. Restricting the polynomial to be divisible by the vanishing linear factor leaves at most nine points to read the remaining five parameters, whose minimum is ten. This argument works on the all-zero transcript of a deterministic adaptive reader as well. The unresolved case is exactly fourteen; the lower bound does not apply to non-interpolation Pfaffian probes that use other chart constructions.

## Replay

Every monomial of every prefix over F_4 and F_8: 126 and 32,766 exact checks respectively.
```js
for(const Q of [4,8]){
 const f={4:7,8:11}[Q],n=Q-1;
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=f;}return z;}
 const M=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>mul(a,b)));
 const I=M.map(row=>row.indexOf(1)),prod=L=>L.reduce((a,b)=>M[a][b],1);
 const chart=[],base=[];
 for(let t=0;t<Q;t++){
  base[t]=chart.length;
  for(let z=1;z<Q;z++)chart.push([M[z][t||1],...Array(n-1).fill(z),...Array(n).fill(t)]);
 }
 const axis=chart.length;
 for(let j=0;j<n;j++)chart.push([...Array(n).fill(0),...Array.from({length:n},(_,i)=>+(i===j))]);
 let checked=0;
 for(let k=1;k<=2*n;k++){
  const W=Array(chart.length).fill(0);
  if(k<=n){
   const t=Array.from({length:k+1},(_,i)=>i);
   for(const z of t)W[z?z-1:axis]=I[prod(t.filter(a=>a!==z).map(a=>a^z))];
  }else if(k<2*n){
   const r=k-n,t=Array.from({length:r+1},(_,i)=>i+1);
   for(const z of t){const w=M[I[z]][I[prod(t.filter(a=>a!==z).map(a=>a^z))]];W.fill(w,base[z],base[z]+n);}
   W[axis+r]=I[prod(t)];
  }else{
   for(let t=0;t<Q;t++)W.fill(I[t||1],base[t],base[t]+n);
   W.fill(1,axis);
  }
  for(let m=0;m<1<<k;m++){let sum=0;
   for(let j=0;j<chart.length;j++)if(W[j]){let z=W[j];for(let b=m;b&&z;b&=b-1)z=M[z][chart[j][31-Math.clz32(b&-b)]];sum^=z;}
   if(sum!==+(m===(1<<k)-1))throw Error([Q,k,m,sum]);checked++;
  }
 }
 console.log({Q,charts:chart.length,checked});
}
```
