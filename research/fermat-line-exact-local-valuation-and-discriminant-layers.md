# Fermat-line nonunit roots: exact local layers and differents

On \(X+Y=Z\) put \(t=X/Z\). This refines [Lagrange's uniform valuation cutoff and effective all-exponent procedure](https://github.com/eliottcassidy2000/math/blob/d3159a83c58f6ea68773cf82b71c948b8fb3e351/research/lagrange_fermat_line_all_exponents_finite_valuation_support_20261212.md), not the off-line generalized Fermat problem.

Let \(F_n(t)=t^n+(1-t)^n-1\), \(n\ge3\), and normalize \(v_p(p)=1\) on an algebraic closure of \(\mathbb Q_p\). Set \(a=v_p(n)\), \(b=a-\mathbf1_{n=p^a}\), and \(d_j=p^{j-1}(p-1)\).

* For \(1\le j\le b\), exactly \(d_j\) nontrivial roots have \(v_p(t)=1/d_j\); these are all positive valuations. Each layer is a single Eisenstein factor over \(\mathbb Q_p\) of degree \(d_j\), with discriminant exponent \(j d_j-p^{j-1}\), exactly the exponent of the corresponding cyclotomic layer.
* For odd \(n\), inversion gives precisely the negatives of those layers, with the same local fields. For even \(n\) negative valuations occur only at \(p=2\) and only if \(n\) is not a power of two. They consist of exactly \(2^a\) roots of valuation \(-1/2^a\), a single Eisenstein factor in \(z=1/t\), with discriminant exponent \(a\,2^a\).
* In particular, prime exponent implies both ratios are units at every finite place. Power-of-two exponent precludes any denominator, though the ratio can have positive dyadic valuation. At a place where a root has nonzero valuation with denominator \(d\) in lowest terms, the local ramification index is a multiple of \(d\). Equal discriminant exponents alone are not a claim of isomorphic local fields.

## Polygon and local irreducibility

Work with \(Q_n=F_n/t\), whose constant term is \(-n\). For \(1\le k\le p^a\) and \(k<n\), its coefficient at degree \(k-1\) has valuation \(a-v_p(k)\): use \(\binom nk=(n/k)\binom{n-1}{k-1}\), where the second factor is a unit by writing its product as \(\prod_{i=1}^{k-1}(n-i)/i\). The lower hull starts with consecutive vertices \((p^j-1,a-j)\), \(0\le j\le b\). Indeed, between successive vertices every interior coefficient has valuation at least the left height. If \(b=a\) the last height is zero and no later coefficient can be lower. If \(n=p^a\), all intermediate binomial coefficients have valuation at least one, the missing top term cancels for odd \(n\), and for even \(n\) the top term is 2 (then \(p=2\)). The last height is one, so again there are no later negative slopes. The [Newton polygon theorem](https://kskedlaya.org/weil-cohom/chapter-11.html) gives the positive layers.

For odd \(n\), inversion permutes the nontrivial roots. For even \(n\), roots with negative valuation must be dyadic by reducing \(G(z)=1+(1-z)^n-z^n=0\) at a positive-depth root \(z=1/t\). At 2 its constant term has valuation 1, all coefficients of degrees \(1,\dots,2^a-1\) have valuation at least 1, and the coefficient at \(2^a<n\) has valuation zero. This is exactly one negative slope of width \(2^a\); for a pure power of two every coefficient is even and the negative slope is absent.

For a layer of width \(d\) with valuation \(1/d\), the minimal polynomial of any root has degree at least \(d\) because its local ramification index is divisible by \(d\), and all its conjugates are in that layer. Thus the monic factor is Eisenstein, its field is totally ramified, and the root is a uniformizer generating the full integer ring over \(\mathbb Z_p\) (the power basis terms have pairwise distinct valuations modulo \(\mathbb Z\)). Positive-layer roots are simple since their derivatives below are nonzero; the reciprocal roots are simple for the same reason.

## Differents

For \(v_p(t)=s=1/d_j>0\), \(v_p(F'_n(t))=a\) from the binomial derivative, hence \(v_p(Q'_n(t))=a-s\). Write \(Q_n\) as its leading coefficient times the product over roots. The leading coefficient valuation plus the sum of all negative root valuations is \(a-b\): for odd \(n\) these are \(a\) and \(-b\); for even \(n\) they sum to zero except at a pure dyadic power, where the sum is one. Roots of valuation zero contribute nothing to the derivative product. Other positive layers contribute
\[
(p^{j-1}-1)s+(b-j)
\]
because a different valuation contributes the minimum of the two valuations. Thus the monic factor of layer \(j\) has derivative valuation \(j-p^{j-1}s\); multiply by \(d_j\) for its discriminant exponent. The cyclotomic comparison follows by differentiating \(\Phi_{p^j}(x)=(x^{p^j}-1)/(x^{p^{j-1}}-1)\) at a primitive root.

For the dyadic reciprocal layer, let \(E\) be the Eisenstein factor of \(G\) and write \(G=EW\). Monic division gives \(W\in\mathbb Z_2[z]\), and \(W(0)\) is a unit as both \(E(0)\) and \(G(0)\) have valuation one. At the positive-depth root, \(v_2(G'(z))=a\), so \(v_2(E'(z))=a\). Multiplying by its degree gives the asserted exponent.

Examples: at exponent \(9\) the first 3-adic layer has degree 2 and discriminant exponent 1; at exponent \(27\) the 3-adic degrees are 2 and 6, with exponents 1 and 9. At exponent \(12\), the dyadic denominator layer has degree 4 and discriminant exponent 8. These are local field restrictions on the Fermat-line slice, not a global classification of off-line solutions.

## Exact coefficient replay

The script independently constructs binomial coefficients and compares the full nonhorizontal polygon with the predicted list at eleven primes through exponent 512. It does not replace the different calculation above.

```javascript
function vp(x,p) {
  if (x===0n) throw Error("zero coefficient");
  let v=0, q=BigInt(p);while (x%q===0n){v++;x/=q;}return v;
}
function slopes(c,p){
  let H=[];
  for(let i=0;i<c.length;i++)if(c[i]!==0n){
    let B=[i,vp(c[i],p)];
    while(H.length>=2){
      const [u,v]=H[H.length-2], [x,y]=H[H.length-1];
      if((y-v)*(i-x)<(B[1]-y)*(x-u))break;
      H.pop();
    }
    H.push(B);
  }
  return H.slice(1).map(([x,y],i)=>[x-H[i][0],y-H[i][1]]).filter(([,dy])=>dy);
}
let count=0;
for(let n=3;n<=512;n++){
  let c=[], b=1n;
  for(let k=0;k<=n;k++){
    if(k>0)c.push((k%2?-b:b)+(k===n?1n:0n));
    b=b*BigInt(n-k)/BigInt(k+1);
  }
  for(let p of [2,3,5,7,11,13,17,19,23,29,31]){
    let a=vp(BigInt(n),p), pure=p**a===n, layers=[];
    for(let j=1;j<=a-(pure?1:0);j++)layers.push([p**(j-1)*(p-1),-1]);
    if(n%2)layers.push(...layers.slice().reverse().map(([l])=>[l,1]));
    else if(p===2&&!pure)layers.push([2**a,1]);
    const actual=slopes(c,p);
    if(JSON.stringify(actual)!==JSON.stringify(layers))throw Error(JSON.stringify({n,p,actual,layers}));
    count++;
  }
}
console.log(count+" exact coefficient Newton polygons checked");
```
