# All cyclic Heisenberg transfers leave an exact affine polynomial kernel

December 11, 2026. This complements the seminar's Jennings-degree and subgroup-position calculations: instead of the loss of one corestriction, ask what is unreadable even after taking **all** order-\(p\) corestrictions on the same split chart. The result is an exact finite theorem about profiles on the regular Heisenberg chart, not a global arithmetic descent statement.

Let \(p\) be odd and \(G=\mathrm{UT}_3(\mathbb F_p)\). For every cyclic \(H\) of order \(p\), read the sum of a profile \(F:G\to\mathbb F_p\) on **each** left coset of \(H\). Use symmetric coordinates \((x,y,s)\), \(s=z-xy/2\), for the usual product with cross term \(xy'\). Then the common kernel of all the readings is exactly
\[
 \{\,F(x,y,s):\deg_{\mathrm{total}}F\le p-2\,\},
 \qquad
 \dim=\binom{p+1}{3}.
\]
Here use the unique reduced polynomial representation with exponents individually below \(p\). For \(p=3\), the four unseen profiles are the independent affine coordinates \(1,x,y,s\). Five distinct subgroup transfers can already leave exactly this kernel, but no choice of four suffices. Exactly 540 of the \(\binom{13}{5}\) choices of five are complete.

## The affine geometry behind the noncommutative norm

In symmetric coordinates the group law is
\[
 (x,y,s)*(a,b,c)=(x+a,y+b,s+c+(xb-ya)/2).
\]
A cyclic subgroup is \(t(a,b,c)\), since the alternating term vanishes on one vector. Its coset through \((x,y,s)\) runs along the ordinary affine line with direction \((a,b,c+(xb-ya)/2)\). Conversely every affine line through that point has this form, by subtracting the displayed fixed cross term from its third direction coordinate. Thus all the subgroup transfers together are exactly *all ordinary affine-line sums*, although one individual subgroup's cosets can point in different affine directions.

The span of line indicators consists of all reduced polynomial functions of total degree at most \(2(p-1)\). One containment follows from expressing a line as the intersection of two independent affine planes, with indicators \(1-(\ell-a)^{p-1}\). In the other direction, every affine plane indicator is a sum of line indicators (partition it into parallel lines), and the product of two plane indicators is the indicator of a line, a plane, or the empty set. The powers \(\ell^r\), \(0\le r\le p-1\), are linear combinations of affine plane indicators; their variable-linear-form spans contain all homogeneous polynomials of degree \(r\). Indeed expand \((t_1x+t_2y+t_3s)^r\) and extract each coefficient by evaluation on the three-dimensional parameter grid: each variable degree is below \(p\) and the multinomial coefficients are nonzero. Every desired monomial of total degree at most \(2(p-1)\) splits into a product of two of degree at most \(p-1\). This proves the span exactly.

The orthogonal complement is the polynomial space of degree at most \(p-2\): monomials of combined degree below \(3(p-1)\) have zero sum on the grid, since some coordinate exponent is below \(p-1\) (including the constant exponent, whose sum is \(p=0\)). Finally reflecting the three exponent digits across \(p-1\) pairs monomials of degree greater than \(2(p-1)\) with those of degree at most \(p-2\), verifying dimension and equality. This also supplies a completely explicit obstruction independent of any individual transfer degree estimate.

## Five subgroup charts are necessary and sufficient at three

For this finite statement the following exhaustive certificate uses only row ranks over \(\mathbb F_3\), not any choice of torus or algebraic model. The left cosets have nine rows per subgroup, and the target rank is \(27-4=23\). The maximal ranks for one through five chosen distinct subgroups are \(9,17,21,22,23\). An explicit complete bank is the order-three subgroups generated in the usual \(z\)-coordinates by \((1,0,0),(0,1,0),(1,1,0),(2,1,0),(1,2,0)\).

~~~js
const F=Array.from({length:27},(_,n)=>[n%3,(n/3|0)%3,n/9|0]);
const idx=([a,b,c])=>a+3*b+9*c;
const mul=([x,y,z],[a,b,c])=>[(x+a)%3,(y+b)%3,(z+c+x*b)%3];
const H=[];
for(const g of F.slice(1)){
  const j=idx(g),j2=idx(mul(g,g));
  if(j<j2)H.push([g,F[j2]]);
}
const blocks=H.map(h=>[...new Set(F.map(a=>
  [idx(a),...h.map(b=>idx(mul(a,b)))].sort((x,y)=>x-y).join(",")))]
  .map(k=>k.split(",").map(Number)));
function rank(rows){
  const A=rows.map(r=>F.map((_,i)=>+r.includes(i)));
  let k=0;
  for(let j=0;j<27;j++){
    const i=A.findIndex((r,i)=>i>=k&&r[j]);
    if(i<0)continue;
    [A[i],A[k]]=[A[k],A[i]];
    for(let i=k+1;i<A.length;i++){
      const b=A[i][j]*A[k][j]%3;
      for(let l=j;l<27;l++)A[i][l]=(A[i][l]-b*A[k][l]+12)%3;
    }
    k++;
  }
  return k;
}
const ranks=Array(6).fill(0);let winners=0;
for(let m=1;m<1<<H.length;m++){
  const T=H.flatMap((_,i)=>m>>i&1?[i]:[]);
  if(T.length>5)continue;
  const r=rank(T.flatMap(i=>blocks[i]));
  ranks[T.length]=Math.max(ranks[T.length],r);
  if(T.length===5&&r===23)winners++;
}
if(ranks.slice(1).join()!=="9,17,21,22,23"||winners!==540)throw Error();
if(rank(blocks.slice(0,5).flat())!==23)throw Error();
~~~

This provides a clean distinction between recovering every profile, which cyclic corestriction cannot do, and recovering all the information available to cyclic corestrictions, which requires just five transfer charts at \(p=3\).
