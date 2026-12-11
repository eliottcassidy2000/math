# Exact height spacing from the autocorrelation polynomial

Complementing the explicit-multiplier construction, Euler observed that the unscaled carry-free reversal-product family already separates its heights. Here is the exact spacing, without a large-leading-term estimate.

Let l=4^k and let z run over the 2^k carry-free products of the four-bit words 1011 and 1101 at position scales 4^j. Write Z(X)=sum b_i(z)X^i. Then Z(X)X^(l-1)Z(X^-1) is independent of every factor choice: a reversal swaps the two appearances of that factor. Thus the entire *autocorrelation by distance*, not just its value at 2, is fixed.

For the binary intercept D(x) from the [one-mark formula](https://github.com/eliottcassidy2000/math/blob/495f1729726a0e7412876dce2d4535bbfbdaf614/05-knowledge/results/hadamard_ferrers_arbitrary_mark_exact_factorization_20261211.md), write c_d(x)=sum_i b_i b_(i+d). Peeling digits gives exactly

    D(x)=1−c_1(x)−sum_{d≥1} 2^(d−1)c_d(x).

Therefore D(z)=D(rev_l(z))=:D0 is literally constant across the fiber, not just approximately constant. Use the normalized two-mark inverse with Q=rev_l(z), V=z, E=G=K=zQ. The initial height is precisely

    H(z)=2A+2K−3+3D0+(3z−1)/2 + ((z−1)/2 mod 2).

In particular the ordering is exactly that of z. For z'<z reversed in order, use the same formula; for z'>z, the gap is 3(z'−z)/2 plus the difference of the two next bits. At k=1 the consecutive starts differ by 2. At every k the fiber has exactly this explicit subset of 2^k starting heights on 3·4^k+3 strong vertices, with no multiplier or error bound.

## Integer identity behind the spacing

The one-mark suffix is U=(2^(l+1)−1)z−1, an even integer. Euler's formula H=2A+2K−3+z+D(z−1)+D(z)+D(Q) follows by the following exact complement calculation. Put x=(z−1)/2, v=2^l−1−x, so U/2=(z−1)2^l+v. For any l-bit x, complementing the pair-distance sum yields

    D(v)=D(x)−(2^l−2)+x+rev_l(x)−b_0(x)−b_(l−1)(x).

The incident weight at bit i is 2^i+2^(l−1−i)−[i=0]−[i=l−1], including the extra adjacent pair. Here b_(l−1)(x)=0, rev_l(x)=2Q−2^l and D(x)=D(z)+x+b_0(x), so D(v)=D(z)+z+1+2Q−2^(l+1). Concatenating the two words contributes the cross term −(z−1)rev_l(v), with no boundary parity term since z−1 is even. As G0(U)=U+D(U/2), this gives G0(U)=D(z−1)+D(z)+z+2K−2 and proves the stated formula. Thus the surviving low bit and the affine address are the full answer.

## Replay
```js
const assert=require("node:assert/strict");
const length=x=>x.toString(2).length;
function rev(x,m){let y=0n;for(let j=0;j<m;j++){y=(y<<1n)|(x&1n);x>>=1n;}return y;}
function D(q){let d=1n;while(q){const b=q&1n;q>>=1n;if(b)d-=q+(q&1n);}return d;}
function G(u){let g=1n;while(u){const b=u&1n;u>>=1n;if(!b)g+=u+(u&1n);}return g;}
let checked=0;
for(let k=1;k<=5;k++){
 const l=4**k, L=1n<<BigInt(l);
 let K, D0;
 const rows=[];
 for(let mask=0;mask<(1<<k);mask++){
   let z=1n;
   for(let j=0;j<k;j++){
     const d=4**j;
     let f=0n;
     for(const r of (mask>>j&1?[0,2,3]:[0,1,3]))f|=1n<<BigInt(r*d);
     z*=f;
   }
   const Q=rev(z,l);
   if(K===undefined){K=z*Q;D0=D(z);}
   assert.equal(z*Q,K);
   assert.equal(D(z),D0);assert.equal(D(Q),D0);
   const J=L*K,A=2n*J-K,U=(2n*L-1n)*z-1n;
   const H=2n*A+D(Q)+G(U)-1n;
   assert.equal(H,2n*A+2n*K-3n+3n*D0+(3n*z-1n)/2n+((z>>1n)&1n));
   rows.push([z,H]);checked++;
 }
 rows.sort((x,y)=>x[0]<y[0]?-1:1);
 for(let i=1;i<rows.length;i++)assert(rows[i][1]-rows[i-1][1]>=2n);
}
console.log({checked});
```
