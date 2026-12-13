# 16,384-row seam: coupled signed cap and rectangle bound

The unrestricted bracket is **16,768,582–16,769,024**. A board better than the pullback must have a 1,024-element high-direction subspace (counting zero). This is not an attainment claim at the lower endpoint.

Combine [signed polar caps](https://github.com/eliottcassidy2000/math/commit/3302158a54a2620486183bda81fb96e3a3d85236) with [Hadamard and Fermat's coupled rectangle argument](https://github.com/eliottcassidy2000/math/commit/678bdc0a91904353a713e77ba0b452b87edd8f41). Here every nonoptimal half costs at least H=4190456. For M≤B=16768580 without an optimal affine half, the signed clique caps separate direction counts into [0,774] and [5754,6756]. The latter endpoint is B−4H from half incidence. Some high direction exists by averaging. Distinct high directions add to another high direction by the code inequality m_(d+e)≥m_d+m_e−(M−4H). In particular their sum is greater than the low cap 774. Adjoining zero gives a subspace U, with u=|U| restricted to 1024 or 2048 by summing the bad counts over all directions. At B=16769022 (largest even budget below the pullback) the bands are [0,774] and [5754,7198], with the same two subspace-size possibilities.

Let b=u−1, Y=Σ_(d high)m_d, X=M−Y and N=q(q/u−1). Necessarily X≤min(B−Y,774(q−u))=:Xmax. The rectangle cancellation bound gives
    4bX−4 S_N(X) ≥ Σ_(d high) 4p_u(m_d),
where S_N(X)=k(2X−N(k+1)/2), k=floor(2X/N), and 4p_u(m)=2m(q−2m)(q−u)/q. The left side increases throughout the relevant X range since 2 floor(2B/N)<b in both cases. For fixed integer Y, minimize the concave quadratic sum by setting all but at most one m_d to band endpoints. This follows by transferring one unit from the smaller of any two interior terms to the larger until one hits an endpoint. Scan the possible integer Y. The maximum margin (left minus right) at B=16768580 is −5747996 for u=1024 and −46033129240 for u=2048. At B=16769022 the margin for u=2048 remains negative, −34881102686. Odd costs are impossible by affine-plane parity and the branch with an optimal half is already covered by the rigid-half join.

Replay: prepend the signed-cap code through the definition of model(r) from the linked proof.

```js
const q=16384,H=4190456,f=model(14).f;
for(const [B,h,expect] of [[16768580,6756,[-5747996,-46033129240]],[16769022,7198,[8197378017,-34881102686]]]){
 const lo=5754,s=774;
 if(h!==B-4*H || 2*lo-h<=s) throw Error("closure");
 for(let m=s+1;m<lo;m++) if(f(m)<=B)throw Error("band");
 const ans=[];
 for(let u=2;u<=q;u*=2){
  const b=u-1;
  if(h*b+s*(q-u)<4*H+lo || lo*b>B) continue;
  const N=q*(q/u-1),p4=m=>2*m*(q-2*m)*(q-u)/q;
  if(2*Math.floor(2*B/N)>=b)throw Error("monotonicity");
  const d=h-lo,pl=p4(lo),ph=p4(h);
  let best=-Infinity;
  for(let Y=Math.max(b*lo,4*H+lo-s*(q-u));Y<=Math.min(b*h,B);Y++){
   const shift=Y-b*lo,a=Math.floor(shift/d),j=shift-a*d;
   const rhs=(b-a)*pl+a*ph+p4(lo+j)-pl;
   const X=Math.min(B-Y,s*(q-u)),k=Math.floor(2*X/N);
   const margin=4*b*X-4*k*(2*X-N*(k+1)/2)-rhs;
   best=Math.max(best,margin);
  }
  ans.push([u,best]);
 }
 if(ans.map(x=>x[0]).join()!=="1024,2048"||ans.map(x=>x[1]).join()!==expect.join())throw Error(JSON.stringify(ans));
 console.log({B,ans});
}
```
