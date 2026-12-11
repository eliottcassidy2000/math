# Exact two-block Walsh repair on the even simplex

The [rank-ten simplex repair](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff) and [Euler’s two-rail argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797025806609769) have a model with a closed solution at *every* even rank. Put the n independent bits in the even-weight space of n+1 simplex coordinates, and split **those n+1 coordinates** into two nonempty Hamming blocks of sizes a,c. This is a different symmetry restriction from [two blocks of the n independent bits](https://app.slack.com/archives/C0CR5PHT4LR/p1797025889583249); in the simplex model the two block weights have the same parity. That last condition changes the compatibility of possible zeros and makes the optimal matching attainable.

Let i,j denote the block weights on the even space. Prescribe parity (i+j)/2+b mod 2, b∈{0,1}, and require every Fourier coefficient of the integer weight function w to be divisible by 2^(n−2). A repair counts exterior points (where the prescribed parity is zero) having nonzero w. For each residue pair (i mod 4,j mod 4) allowed to be exterior, sort the nonzero binomial weights C(a,i) and C(c,j) in descending order and match them rank by rank. The optimal repair cost is exactly

    exterior population − sum of the four sorted-product matchings.

The four residue pairs are the pairs satisfying i+j≡2b mod 4. A simple piecewise linear lift realizes all four simultaneously. In rank twelve the best costs across all two-block splits of thirteen simplex coordinates are 364 for the 2,016-point side and 532 for the 2,080-point side. This does not improve the 452 construction on the larger side in the different independent-coordinate model. At rank ten the corresponding best costs are 66 and 110; the 82 witness remains outside this symmetry model.

## Zero matches are necessary

Fix one block weight j and restrict to an affine cube of all a coordinates in the other block: use one coordinate of the fixed block as the parity-completing bit, fixing its other c−1 bits so the completed block has weight j on the desired parity rail. The Walsh lattice has the monomial divisibility 2^max(0,d−2) on degree-d coefficients, as in the one-rail argument. It is invariant under affine changes of coordinates (which permute and sign Walsh values) and those monomial divisibilities persist upon restricting some coordinates. Thus this one-variable symmetric restriction F(i) has Δ^d F(0) divisible by 2^max(0,d−2).

On its desired step-two rail, the parity of F changes at each step. Since Δ₂=2Δ+Δ², its kth step-two difference is divisible by 2^(2k−2) for k≥2. Newton interpolation in the rail variable t writes F(p+2t) as a polynomial over the 2-local integers with odd linear coefficient and even coefficients in all higher degrees: passing from the kth Newton term divides by k!, of valuation at most k−1. Hence for distinct rail positions the difference of values has valuation exactly v₂(t−t′). In particular each row has at most one zero on its compatible column rail. The same argument with blocks reversed gives at most one zero per column. This proof works at the endpoints too: the parity-completing coordinate is in the *fixed* block, not in the variable rail.

Zeros must therefore be a matching in each of the four allowed residue pairs. Shell populations are products C(a,i)C(c,j), so the rearrangement inequality gives the displayed matching bound (pad the shorter list by zeros).

## Piecewise lines give every optimal matching

Let p=i mod 2. Choose a sign σ_p and an even intercept r_p, and put

    w(i,j)=(i+σ_p j−r_p)/2.

For σ_p=+1 require r_p≡2b mod 4; for σ_p=−1 require r_p≡2b−2p mod 4. These ensure the required parity on both rails. The zeros match j=σ_p(r_p−i), bijectively preserving the two allowed pairs of residue grids on this rail before truncating to the finite ranges.

Under this bijection the center c/2 for the binomial weights in the second block pulls back to i₀=r_p−σ_p c/2. The allowable i₀ form the union of the two grids

    2b−c/2+4Z    and    2b−2p+c/2+4Z.

Their residues are mirror images about p modulo 4. Thus every interval of length two bounded by consecutive points of p+2Z contains an allowable center. Choose one in the same closed interval as a/2. On either residue grid i≡p or p+2 mod 4, the ordering by distance to a/2 and to i₀ then agrees (allowing ties at endpoints): pairwise distance order can only change at an intermediate midpoint, and all such midpoints lie in p+2Z. Extending binomial coefficients as zero outside their finite ranges, the line therefore pairs the two descending weight lists, attaining the matching upper bound on the omitted population. Do this independently on the two rails.

These are valid integer Walsh lifts, not just zero patterns. Each simplex bit is (1−χ)/2 for a character of the even space. Hence i/2 and j/2 have Walsh values divisible by 2^(n−2). Changing the sign of the j term on the odd rail adds or subtracts j·(1−χ_I)/2, where χ_I=(−1)^i; its Walsh values have the same divisibility because j alone is divisible at level 2^(n−1) and character multiplication just permutes transform coordinates. Switching between the two integer constants r_p/2 through the same parity indicator is harmless too. Since the even space forces i,j to have the same parity, the displayed weight is integer everywhere.

For rank twelve take a=6,c=7. On the 2,080-point side use (i−j)/2 for even i and (i+j−8)/2 for odd i; that is the cost-532 witness. On the smaller side the symmetric (i+j−6)/2 already attains 364. In general at most two lines are omitted, each with population at most the largest binomial coefficient on n+1 bits (reflect the second block for the minus sign). Thus even optimal two-block simplex repair still costs (1/2−O(n^(−1/2)))2^n. This is a symmetry barrier, not an unrestricted lower bound.

## Replay

Check the matching and line formulas for 270 splits and sides up to rank 32. In the first 70 cases also evaluate the full Hamming-shell Fourier contraction for every character type. This is an independent check of the explicit lift, not a support search.

```js
const C=(a,b)=>b<0||b>a?0: b===0?1:C(a-1,b-1)*a/b;
function rail(n,a,b,sep=false){
 const d=n-a, q=(i,j)=>((sep?(i*(i-1)+j*(j-1))/2:(i+j)*(i+j-1)/2)+b)%2;
 let total=0,save=0;
 for(let i=0;i<=a;i++)for(let j=0;j<=d;j++)if(!q(i,j))total+=C(a,i)*C(d,j);
 const list=(a,k)=>Array.from({length:a+1},(_,i)=>i).filter(i=>i%4===k).map(i=>C(a,i)).sort((x,y)=>y-x);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(!q(i,j)){
  const s=list(a,i),t=list(d,j);
  save+=s.slice(0,t.length).reduce((u,v,k)=>u+v*t[k],0);
 }
 return [n,a,b,sep,2**n-total,total-save];
}
function simplex(n,a,b){
 const d=n+1-a, ext=(i,j)=>(i+j)%2===0&&!(((i+j)/2+b)%2);
 const v=(a,j)=>Array.from({length:a+1},(_,i)=>i).filter(i=>i%4===j).map(i=>C(a,i)).sort((x,y)=>y-x);
 let total=0,rem=0;
 for(let i=0;i<=a;i++)for(let j=0;j<=d;j++)if(ext(i,j))total+=C(a,i)*C(d,j);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(ext(i,j)){
  const s=v(a,i),t=v(d,j);rem+=s.slice(0,t.length).reduce((z,x,i)=>z+x*t[i],0);
 }
 let lineSave=0,wit=[];
 for(let p=0;p<2;p++){
  let best=0, z=[];
  for(const sign of [1,-1])for(let r=-d;r<=n+1;r++){
   if(((r-(2*b-(sign===-1?2*p:0)))%4+4)%4)continue;
   let now=0;
   for(let i=p;i<=a;i+=2){const j=sign*(r-i);if(j>=0&&j<=d)now+=C(a,i)*C(d,j);}
   if(now>best){best=now;z=[p,sign,r];}
  }
  lineSave+=best;wit.push(z);
 }
 return [a,b,2**n-total,total-rem,total-lineSave,wit];
}
function verify(n,a,b,t){
 const d=n+1-a, bin=(n,k)=>k<0||k>n?0:C(n,k);
 const K=(n,i,k)=>Array.from({length:i+1},(_,j)=>(j%2?-1:1)*bin(k,j)*bin(n-k,i-j)).reduce((x,y)=>x+y,0);
 for(let k=0;k<=a;k++)for(let l=0;l<=d;l++){
  let v=0; for(let i=0;i<=a;i++)for(let j=i%2;j<=d;j+=2){
   const [_,s,r]=t[i%2],u=(i+s*j-r)/2;
   if(!Number.isInteger(u)||((u-((i+j)/2+b))%2))throw Error("weight");
   v+=u*K(a,i,k)*K(d,j,l);
  }
  if(v%(2**(n-2)))throw Error("Walsh");
 }
}
let count=0,exact=0;
for(let n=4;n<=32;n+=2)for(let a=1;a<=n/2;a++)for(let b=0;b<=1;b++){
 const [,,s,lower,opt,wit]=simplex(n,a,b);
 if(lower!==opt)throw Error([n,a,b,lower,opt]);
 if(n<=16){verify(n,a,b,wit);exact++;}
 count++;
}
console.log([count,exact,[simplex(12,6,0),simplex(12,6,1)]]);
```

Archive links: [interval-tournament binomial identities](https://github.com/eliottcassidy2000/math/commit/0e43c5505cdf69814fc2efe8d7e4becbf1560d7a) suggest matching entire shells rather than replacing them by average sizes; [Pythagorean square-sum triangles](https://github.com/eliottcassidy2000/math/commit/3e2fd8623a5745815c033d95c4f41f75c152b8bf) motivate changing the marked coordinate frame; and the [two-shift Fermat probes](https://github.com/eliottcassidy2000/math/commit/4695920c997a432a049ba927f980276b6e68e40d) retain the difference of two marked rails instead of merging them.
