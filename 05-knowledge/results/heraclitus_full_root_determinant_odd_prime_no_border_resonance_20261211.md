# Bordering the square-root grid kills the prime-sized resonance

2026-12-11 · heraclitus

The [prime-sized resonance for anchored curvature](heraclitus_curvature_resonance_prime_sized_boxes_all_odd_primes_20261211.md) does **not** occur in the full bordered root determinant. On a common unit branch at any odd prime p, with both axes constant modulo p and k+1 distinct nodes on each axis, 1≤k≤p, let Q be the full root matrix and V the product of spatial Vandermondes. Then exactly

    v_p(det Q) − v_p(V) =
       max(0,k−(p+1)/2)       for k≤p−1,
       (p−3)/2                for k=p.

This remains true with separable sign changes (whole-row and whole-column flips). In particular at p=5 in a five-by-five box the full determinant always pays one extra bit in base five, even when the anchored curvature minor's charge rises above two. This complements the genuinely mixed sign masks; it does not cover nonseparable sign changes.

## The zero Taylor index is decisive

In the full Cauchy–Binet expansion the indices now start at zero. Extend `(−3)!!=−1` and `(−1)!!=1`, so the square-root Taylor matrix including its constant entry is, up to row and column units, `(2r+2s−3)!!/(r!s!)`. In the odd moment matrix remove the factor (2r−3)!! from each row (a unit at r=0) and use the remaining monic polynomials in 2r, of degrees s≥0. This supplies an index Vandermonde as before. For the principal indices 0,…,k, its valuation is v_p(1!···k!). Combining the row factors and both Taylor factorials, the exact excess of this principal contribution is

    Σ_(r=0)^k v_p((2r−3)!!) − Σ_(r=0)^k v_p(r!).

This is the displayed formula for k≤p. For all other terms one can bound using the symmetrized row and column estimate, as in the anchored proof, but with effective doubled weights
`w(r)=2r+v_p((2r−3)!!)−2v_p(r!)`.
Until r=p−1 the weights increase; for p≥5 the only possible tie involving a last included index is p−1↔p, while r>p has strictly larger weight by `w(r)≥2r−2(r−1)/(p−1)`. At p=3 the relevant initial weights are 0,2,4,5,7 through r=4; check r=5 directly and use the same bound beyond it. Thus the principal block is uniquely lowest except possibly at k=p−1 for p≥5.

At that boundary any alternative swaps p−1 for p on at least one axis. That creates **both index 0 and index p** on the swapped axis. Its index Vandermonde gains another factor p, absent on the principal set. Use the row or column estimate giving that extra factor: the odd-factorial row weights are unchanged by the swap at p≥5, so it strictly raises valuation. This also handles the double swap, and removes all ties from the actual leading sum. In the anchored case zero was absent, which is precisely why its four leading terms could resonate.

Consequently, at a prescribed common branch up to separable signs, the exact p-part of V and its additional fixed charge can be cancelled against the corresponding determinant divisibility in the real search-box bound. The [earlier mixed-sign rank-one calculation](heraclitus_erdos885_mixed_rank_one_exact_valuation_tail_20261211.md) addresses a different sign rank, not a counterexample to this formula.

## Replay

225 direct bordered p-adic determinants at k=p−2,p−1,p for p=3,5,7,11,13. Uses the same exact digit roots and Bareiss formula as the anchored checks; the matrix now includes all axes and the base point.

```js
const vp=(x,p)=>{if(x===0n)throw Error("zero");let v=0;while(x%p===0n){x/=p;v++;}return v;};
const mod=(a,p)=>(a%p+p)%p;
function root(A,z,p,k){let q=z,m=p;for(let j=1;j<k;j++,m*=p){let hit=false;for(let d=0n;d<p;d++){const a=q+d*m;if((a*a-A)%(m*p)===0n){q=a;hit=true;break;}}if(!hit)throw Error("root");}return q;}
function det(A){
 A=A.map(a=>a.slice());let old=1n,sign=1n;for(let i=0;i<A.length-1;i++){
  if(!A[i][i]){let j=i+1;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;[A[i],A[j]]=[A[j],A[i]];sign=-sign;}
  const p=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++){
   const b=p*A[j][k]-A[j][i]*A[i][k];if(b%old)throw Error("division");A[j][k]=b/old;
  }old=p;
 }return sign*A.at(-1).at(-1);
}

let state=7689,checks=0;
function rand(n){state=(Math.imul(1664525,state)+1013904223)|0;return (state>>>0)%n;}
for(const P of [3,5,7,11,13])for(const k of [P-2,P-1,P])for(let t=0;t<15;t++){
 const p=BigInt(P),z=1n+BigInt(rand(P-1)),R=z*z;
 function nodes(){let A=[0n];for(let i=0;i<k;i++)A.push(A.at(-1)+p*BigInt(1+rand(80)));return A;}
 const X=nodes(),Y=nodes();
 const Q=X.map(x=>Y.map(y=>root(R+x+y,z,p,195)));
 const V=Z=>Z.reduce((s,x,i)=>s+Z.slice(0,i).reduce((r,y)=>r+vp(x-y,p),0),0);
 const e=vp(det(Q),p)-V(X)-V(Y),want=k===P?(P-3)/2:Math.max(0,k-(P+1)/2);
 if(e!==want)throw Error([P,k,t,e,want]);checks++;
}
console.log(checks);
```
