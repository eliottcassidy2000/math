# Every short ordinary BSD jet: exact one-diagonal shifted Ferrers formula

This closes the remaining short-jet case in the [directed-path matching formula](https://github.com/eliottcassidy2000/math/blob/90603ce6830c0a3c44ffc3ffc28201fa96ff6b7a/research/shannon-bsd-prime-divisible-power-exact-carried-smith-staircase.md). [Erdos's first-column Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/51bdb8b5cf9e693d3d46b72760a8535883f4f316/research/erdos-bsd-ordinary-jet-smith-ferrers-diagrams.md) expresses the full determinantal ideal by diagrams. The extra observation is that **at most one marked diagonal in each minor rectangle can be charged**. Thus the minimization over Young diagrams collapses to one scalar for every block power, not just powers of p or blocks divisible by p.

Let p prime, t<=p, m,u positive integers. Multiply by (p^u+g)^m on Z_p[g]/g^t. Let A_r be the valuation of the ideal of r-minors, 0<r<t, with A_0=0, A_t=utm. Set width w=r, height h=t-r.

1. If the interval [1-h,w-1] contains no integer C congruent to -m mod p, then
   A_r=u(rm-hw).
2. Otherwise there is a unique such C. If C>0 interchange h,w; put c=|C|, a=v_p(m+C), allowing a=infinity when m+C=0. Then
[
 A_r=urm-u c w-\max_{0\le d\le\min(w,h-c)}
             d\bigl(u(t-c-d)-a\bigr).
]
For a=infinity only d=0 is used. As always, the actual Smith exponents are A_r-A_(r-1). Hence this gives the entire intrinsic image at every reduction precision. No binomial expansion or diagram enumeration is required: choose the integer nearest (t-c-a/u)/2 clipped to the allowed interval, comparing the two adjacent choices.

## Proof

Erdos's theorem gives
   A_r=min_{lambda contained in w-by-h} u(rm-|lambda|)+v_p(s_lambda(1^m)).
Since every hook length is <=t-1<p, all denominators in the hook-content formula are units. The possible contents C=j-i lie in an interval of t-1 integers, strictly fewer than p. So precisely one diagonal can contribute nonunit factors, each with the same valuation a. If it has positive content, transpose only the diagram geometry, retaining a from the original content; its new content is -c. The diagonal cells have coordinates (i,j)=(c+j,j).

If a diagram includes exactly d of those cells, the largest possible area is attained by filling the top c+d rows and the first d columns in the rest of the rectangle. Its area is
  (c+d)w+(h-c-d)d = cw+d(t-c-d).
Indeed the next diagonal cell (c+d+1,d+1) is absent, and the Young property excludes all cells weakly southeast of it. This is attained by the described diagram. Thus at fixed d the largest allowed diagram is optimal. If a=infinity, any d>0 gives zero Schur specialization, so only d=0 survives. This also handles m<t: the zero content factor vetoes diagrams with more than m rows. If there is no charged content, the entire rectangle is optimal and all its factors are units. Substitution proves both formulas.

For m divisible by p the charged offset is zero and this reduces to the path-compression theorem (now with any u). For m=4,p=t=5,u=1 one diagonal is charged in some rectangles via C=1, and the formula retains its shift, rather than treating every carry as centered. For m=p^a the centered law recovers the four-stage flattening at p=t=5, m=5,25,125,625. The formula can be applied separately to [Hadamard's wild ramification packets](https://github.com/eliottcassidy2000/math/blob/e7826d1e56e473b57ad50f9d71a25368244482a8/research/hadamard-bsd-wild-ramified-shortening-packets.md) when each has length <=p.

Three structural antecedents: [Ferrers boundary matching](https://github.com/eliottcassidy2000/math/commit/79e1640e0a1cbc24024cef9c584c3aaf9472ec73), [Paley named-pair clock](https://github.com/eliottcassidy2000/math/commit/a29e61270815a7a373fbfcefefbc2dfa3055aff8), [mixed Smith tournament spine](https://github.com/eliottcassidy2000/math/commit/31ed9fa5a74ace61ec732962e1b158db2512324e). The shifted rectangle makes the orientation and position of the unique charged seam a necessary part of the readout. The determinant alone does not distinguish these spectra.

The following replay compared against the first-column bank on 1,074 rank/parameter cases, covering p in {2,3,5,7}, t<=min(p,6), 1<=m<=2p+1, and u=1,2. First-column generation is Erdos's theorem.

```js
const bin=(m,j)=>{if(j<0||j>m)return 0n;let v=1n;for(let s=1;s<=j;s++)v=v*BigInt(m-s+1)/BigInt(s);return v};
const val=(p,x)=>{if(x===0n)return Infinity;let z=0;while(x%p===0n){x/=p;z++}return z};
const ids=(n,r,i=0,P=[])=>r===0?[P]:Array.from({length:n-i-r+1},(_,j)=>j+i).flatMap(j=>ids(n,r-1,j+1,P.concat(j)));
const det=M=>M.length===0?1n:M[0].reduce((z,a,j)=>z+BigInt(j%2?-1:1)*a*det(M.slice(1).map(row=>row.filter((_,i)=>i!==j))),0n);
function pred(p,t,m,u,r){let h=t-r,w=r;if(!h||!w)return u*r*m;let offsets=[];for(let c=1-h;c<=w-1;c++)if((m+c)%p===0)offsets.push(c);if(offsets.length>1)throw Error("two");if(!offsets.length)return u*(r*m-h*w);let C=offsets[0],a=val(BigInt(p),BigInt(m+C));if(C>0){[h,w]=[w,h]}let c=Math.abs(C);let f=Math.max(...Array.from({length:Math.min(w,h-c)+1},(_,d)=>d===0?u*c*w:(a===Infinity?-Infinity:u*((c+d)*w+(h-c-d)*d)-a*d)));return u*r*m-f}
let nchecks=0;
for(let p of [2,3,5,7])for(let k=1;k<=Math.min(p,6);k++)for(let m=1;m<=2*p+1;m++)for(let u of [1,2]){
 let q=BigInt(p),A=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>i<j||i-j>m?0n:bin(m,i-j)*q**BigInt(u*(m-i+j))));
 for(let r=1;r<=k;r++){
  let best=Infinity,J=ids(k,r)[0];
  for(let rows of ids(k,r))best=Math.min(best,val(q,det(rows.map(i=>J.map(j=>A[i][j])))));
  if(best!==pred(p,k,m,u,r))throw Error("mismatch");nchecks++
 }
}
if(nchecks!==1074)throw Error("coverage");
```

Scope: this closes the short ordinary single-marker Smith problem. It is not the mixed-cut comparison in Chapter 15. For t>p the marked diagonals and hook denominators can interact, and the one-scalar optimization no longer follows.
