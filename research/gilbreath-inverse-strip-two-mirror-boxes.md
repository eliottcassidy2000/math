# Inverse Gilbreath strips: where two mirror boxes stop being a product

Euclid's [one-append mirror criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/30b81e943de64396e15819a9bfaa4df2031a3a05/research/gilbreath-last-receipt-exact-reset-mirror-criterion.md) is a Cartesian product. Two appends already need a seam. Here is an exact finite transfer, followed by a genuine-prime example where multiplying the single-depth marginals is wrong by a factor of about 967.

## Exact inverse strip

Use depth zero for the incoming gap. At depth j the old candidate edge has entry a_j; the successive appended edges have F^r_j, where F^0_j=a_j, F^r_0=x_r and F^r_(j+1)=|F^r_j−F^(r−1)_j|. Fix the last edge F^k=z through depth L, allowed old entries D_j (0≤j<L), and optionally an intermediate right boundary at L. At depth j a state is (F^1_j,…,F^(k−1)_j). For k≥2 retain the state only if |z_j−F^(k−1)_j|=z_(j+1). For each a_j in D_j update the intermediate vector by the fold equation. For k=1 the state is empty and the test is |z_j−a_j|=z_(j+1).

Start from (x_1,…,x_(k−1)); also require z_0=x_k. End in the permitted states at depth L (all if no right boundary). Each legal old edge gives exactly one labeled path, since all carries are deterministic. Conversely every accepted path supplies an old edge with the prescribed last edge. When start and end conditions are given, discard all vertices not on a full path. At a cut with one live state the count factors; otherwise sum over live states the product of the counts on the two sides.

For k=2 this is a chain of matrices of size at most 2 after pruning: at depths j<L the surviving carry b_j lies in the nonnegative set {z_j+z_(j+1),z_j−z_(j+1)}. The entry for b→b' is the number of distinct elements of D_j in {b+b',b−b'}. The same matrix may instead record the polynomial sum of q^[a_j≠a*_j] on those labels to obtain the exact edit-count enumerator relative to a reference edge a*. This replaces the false product over single-depth marginals with a product of exact local matrices. A similar bound for general k is 2^(k−1) possibilities for an intermediate slice *given its successor slice*: invert from the last row down, with at most two nonnegative options at each stage. This is a branching bound, not a uniform bound on all forward live states.

## Genuine-prime finite example, not the original height box

Use the [same anchor and prime continuation](https://github.com/eliottcassidy2000/math/blob/14e9715b081344342f072af8fe663a4ba11ce1ab/research/gilbreath-last-receipt-full-lift-box-exact-reset-51.md), anchor 1965289, target z the genuine edge at append 51, two appended half-gaps 3,3. At append 49 let a_j be any value in [0,16] of the genuine parity for j<125, fixing the genuine values for 125≤j<144. Pin the intermediate carry at depth 144 to the genuine append-50 value. Under exactly these conditions:

* Complete inverse fiber: **6926058141647879798784000** old edges.
* Cartesian product of supported individual coordinates: **6699981196401006122851368960** edges.
* Both a_2=8 and a_3=0 occur separately, never together. The genuine z starts (3,0,1,3,1,1). Since |z_1−b_1|=z_2 we have b_1=1, and since |1−b_2|=3 we have b_2=4. Hence a_2=8 forces b_3=4. With a_3=0 it forces b_4=4, but z_4=z_5=1 requires b_4=0 or 2.

This counts a pinned inverse fiber of the genuine endpoint, not the forward images of the original lift box, and does not extend the already certified append-51 reset to other anchors. It makes the next inverse target precise: intersect the final mirror condition with the actual forward-reachable strip, rather than with independently attainable heights.

## Minimal replay (JavaScript, no dependencies)

```js
const N=1969000,A=1965289,L=144,mark=new Uint8Array(N+1),p=[];
for(let n=2;n<=N;n++)if(!mark[n]){
  if(n>2)p.push(n);
  for(let m=n*n;m<=N;m+=n)mark[m]=1;
}
let i0=p.indexOf(A), e=Array(L+1).fill(0), r={};
if(i0<0)throw Error("anchor");
for(let i=1;i<=i0+51;i++){
  let u=[(p[i]-p[i-1])/2];
  for(let j=1;j<=L;j++)u[j]=Math.abs(u[j-1]-e[j-1]);
  e=u;if(i>=i0+49)r[i-i0]=e;
}
const [a,b,z]=[r[49],r[50],r[51]], R=[], V=[new Map([[b[0],1n]])];
for(let j=0;j<L;j++){
  const E=[], C=new Map(), D=j<125?Array.from({length:17},(_,k)=>k).filter(k=>k%2===a[j]%2):[a[j]];
  for(const [s,c] of V[j])if(Math.abs(z[j]-s)===z[j+1])for(const x of D){
    const t=Math.abs(s-x);
    E.push([s,x,t]);C.set(t,(C.get(t)||0n)+c);
  }
  R.push(E);V.push(C);
}
let S=new Set([b[L]]), P=1n, W=[];
for(let j=L-1;j>=0;j--){
  W[j]=R[j].filter(([s,x,t])=>S.has(t));
  P*=BigInt(new Set(W[j].map(([s,x,t])=>x)).size);
  S=new Set(W[j].map(([s,x,t])=>s));
}
const F=V[L].get(b[L]);
if(F!==6926058141647879798784000n||P!==6699981196401006122851368960n)throw Error("count");
if(!W[2].some(e=>e[1]===8)||!W[3].some(e=>e[1]===0)||
   W[2].some(e=>e[1]===8&&W[3].some(f=>f[0]===e[2]&&f[1]===0)))throw Error("seam");
console.log(String(F),String(P));
```

## Archive transfers

* [Exact tiles and zero-run contraction](https://github.com/eliottcassidy2000/math/blob/13ec264c611d55b938f02aefab29cb7bec6094c2/research/gilbreath-weighted-fold-tiles-after-zero-contraction.md): the same insistence on named interfaces, here counting globally consistent inverse paths rather than minimizing forward height.
* [Additive frieze and tournament simplex](https://github.com/eliottcassidy2000/math/blob/13ec264c611d55b938f02aefab29cb7bec6094c2/research/m3c-frieze-tournament-simplex-exact-score-recovery.md): sign or support is insufficient; a marked matrix carries the actual composable quantities. These inverse strip matrices are nonnegative counts, not determinant-one shears.
* [Dyadic prime-phase fault bank](https://github.com/eliottcassidy2000/math/blob/13ec264c611d55b938f02aefab29cb7bec6094c2/research/fermat-gilbreath-dyadic-prime-phase-folds-fault-tolerant-rectangle.md): reuse the exact parity domains but let the actual unsigned carry select branches. The supported-parity ghost above cannot be dismissed by a parity collision test.
