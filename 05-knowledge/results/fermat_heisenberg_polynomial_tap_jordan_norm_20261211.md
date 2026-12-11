# Polynomial Heisenberg clocks: a central norm and a smaller Smith test

Session 272, Dec 11, 2026. This generalizes the [two-tap Jordan classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796973987803449) to arbitrary taps on the commuting \(y,z\) plane plus one \(x\) tap. The whole central lift drops out of the invariant, but nonlinear dependence on \(y\) produces new chain lengths. These are linear convolution clocks, not the nonlinear Rule 30 clock.

Let \(K\) be any field of odd characteristic \(p\). Use \(yx=xyz\), \(z\) central, and \(x^p=y^p=z^p=1\). On \(K[H_p]\), let \(T\) act as right multiplication by \(N=x-f(y,z)\), with \(f(1,1)=1\). The reversible clock is \(1+N\); its unipotent Jordan sizes are the nilpotent sizes of \(T\).

## The exact test

Use \(w=z-1\), \(B=K[T]/T^p\), \(A=B[y]/(y^p-1)\), \(g=T+f(y,1)\), and \(D=y\partial_y\). In \(A\) calculate
\[
L=-D^{p-2}\left(\frac{Dg}{g}\right).
\]
Equivalently, if \(Dg/g=\sum a_j(T)y^j\), discard \(a_0\) and replace \(a_j\) by \(-a_j/j\) for \(j=1,\ldots,p-1\). The inverse of \(g\) here is \(g^{p-1}\), since \(g^p=1\) in \(A\).

Take the Smith exponents \(s_1,\ldots,s_p\) of multiplication by \(L\) on the free \(B\)-module with basis \(1,y,\ldots,y^{p-1}\), recording a zero diagonal as exponent \(p\). The Jordan multiset consists of:
- \(p(p-2)\) blocks of size \(p\);
- for each \(s_i\), blocks of sizes \(2p-s_i\) and \(s_i\), discarding a size zero.

In particular the minimum number of sensors with an unrestricted time horizon is \(p(p-1)+\#\{i:s_i>0\}\), even for actual vertex reads. Indeed vertex coordinate rows span the dual and some of their images form a basis of its quotient by the nilpotent operator; those rows generate the full dual by nilpotence. The statement does not give the optimal finite horizon for physical reads. All clocks with the same \(f(y,1)\) have the same Jordan form, even when their marked physical-site layouts differ.

## Proof

Let \(R=K[w,y]/(w^p,y^p-1)\) act on the left. In the right-time module, \(x^{k+1}=(T+f(z^{-k}y,z))x^k\), where coefficients on the right-hand side act from the left. It follows that the module is the cyclic \(R[T]\)-quotient by
\[
P(T)-1,\qquad P(T)=\prod_{s\in\mathbf F_p}(T+f(z^s y,z)).
\]
The quotient is free of rank \(p\) over \(R\) by monicity; its map onto \(K[H_p]\) sending the generator to \(1\) is therefore an isomorphism. The use of a cyclic product is analogous to the classical [Heisenberg group determinant](https://www.math.ksu.edu/~pinner/Pubs/HeisenbergAug3.pdf); the computation here is in the modular, nonreduced coefficient ring.

Work first with formal time and put \(\ell=\log(1+w)\) truncated at \(w^p\). Write \(G=T+f(y,z)\) and \(h_s=(T+f(e^{s\ell}y,z))/G\); \(G\) is a unit in the formal time ring. Truncated exponential and logarithm are inverse on \((w)\) and turn products into sums modulo \(w^p\) because denominators through degree \(p-1\) are invertible. For each \(d<p\), the coefficient of \(\ell^d\) in \(\log h_s\) is a polynomial in \(s\) of degree at most \(d\). Summing over the field kills all powers below \(p-1\), including the constant; \(\sum_s s^{p-1}=-1\). In degree \(p-1\), the \(s^{p-1}\ell^{p-1}\) term uses all its degree from the moving argument and thus only sees \(z=1\) in the coefficients of \(f\). Its coefficient is
\[
[v^{p-1}]\log \frac{g(e^v y)}{g(y)}
 =\frac{D^{p-2}(Dg/g)}{(p-1)!}=-D^{p-2}(Dg/g).
\]
The derivative identity follows by differentiating the formal log first, so no logarithm of \(g(y)\) itself is needed. Since \(\ell^{p-1}=w^{p-1}\), and \(G^p=1+T^p\), this proves \(P=(1+T^p)(1-w^{p-1}L)\) with \(L\) temporarily in formal time.

It follows that \(wT^p=0\), and then \(T^p=w^{p-1}L\) using \(L\) modulo \(T^p\). In particular \(T^{2p}=0\), so the formal time calculation recovers the original finite module (alternatively \(P-1\) reduces to \(T^p\) modulo the nilpotent ideal \((w)\)). The monic normal forms \(w^i y^j T^k\), \(0\le i,j,k<p\), show that the middle \(w\)-layers split as \(p(p-2)\) ordinary length-\(p\) strings. The bottom and top have relations \(T^p a=L b,\ T^p b=0\) in vector notation. Row/column operations over \(B\) lift to invertible formal-time basis changes, and reduce \(L\) to the stated diagonal. The two-by-two relation with coefficient \(T^s\) has determinant \(T^{2p}\) and smallest Smith exponent \(s\), including \(s=p\) for a zero diagonal. This gives the claimed blocks.

## A reversible three-tap example

At \(p=5\), use \(f=1-y+y^2\), so the actual clock is \(x+y-y^2\). The five exponents are \(0,0,0,2,3\), producing sizes \(10\) (three copies), \(8,7,5\) (fifteen copies of \(5\)), \(3,2\). This requires \(22\) physical sensors with unlimited time. Unlike the base-field reversible two-tap cases, it has unequal intermediate lengths \(7,8\), not just \(5,10\).

For an independent check of all power ranks, the following program works directly in the 125 group coordinates, with neither formal logarithms nor Smith reduction. It also checks the same entire profile after a nonzero central lift, adding \((z-1)y^2+2(z^2-1)y^3\) to \(f\). The rank sequence is \(125,103,81,60,40,20,15,10,6,3,0\).

~~~js
function powerRanks(p, taps) {
  const m = p**3, mod = a => (a%p+p)%p;
  const id = (i,j,k) => (mod(i)*p+mod(j))*p+mod(k);
  const inv = a => { for (let b=1; b<p; b++) if (mod(a*b)===1) return b; };
  const rank = rows => {
    const a=rows.map(v=>v.slice()); let r=0;
    for(let c=0;c<m;c++) {
      let s=r; while(s<m&&!a[s][c])s++; if(s===m)continue;
      [a[r],a[s]]=[a[s],a[r]];
      for(let i=r+1;i<m;i++) if(a[i][c]) {
        const f=mod(a[i][c]*inv(a[r][c]));
        for(let j=c;j<m;j++)a[i][j]=mod(a[i][j]-f*a[r][j]);
      } r++;
    } return r;
  };
  const destinations = Array.from({length:m},(_,s)=>{
    const i=Math.floor(s/p**2), j=Math.floor(s/p)%p, k=s%p;
    return [[id(i+1,j,k+j),1], ...taps.map(([b,c,v])=>[id(i,j+b,k+c),-v])];
  });
  let rows=Array.from({length:m},(_,i)=>{const a=new Uint8Array(m);a[i]=1;return a;});
  const ranks=[m];
  for(let u=1;u<=2*p;u++){
    rows=rows.map(a=>{const b=new Uint8Array(m);for(let s=0;s<m;s++)if(a[s])
      for(const [t,v] of destinations[s])b[t]=mod(b[t]+v*a[s]);return b;});
    ranks.push(rank(rows));
  } return ranks;
}
const base=[[0,0,1],[1,0,4],[2,0,1]], pert=[...base,[2,1,1],[2,0,-1],[3,2,2],[3,0,-2]];
const shape=[10,10,10,8,7,...Array(15).fill(5),3,2];
const expected=Array.from({length:11},(_,j)=>shape.reduce((s,d)=>s+Math.max(d-j,0),0));
for(const taps of [base,pert]){
  const got=powerRanks(5,taps);
  if(String(got)!==String(expected))throw Error(got+" != "+expected);
}
console.log(expected);
~~~
