# Degree 14 cancels; only three terms remain for the order-244 fifth digit

The 81-row Paley line quotient has C₁₄=[z¹⁴]per(I+zB)≡0 mod 243. After the [earlier rooted reductions](PALEY-243-LINE-ROOTED-GRAPH-REDUCTION.md), the only unsettled terms are C₁₆,C₁₈,C₂₀. This does not give the whole fifth digit.

For k=14, the even-cycle denominator lcm is 645120, of 3-adic order two, so the rooted ledger is computed modulo 27. The [exact replay](paley-rooted-degree14.cpp) collects 79,682,357 nonzero reductions into 134,722 labeled multiplicity keys. After signed canonicalization, the ledger is **empty**. The replay uses per-vertex multiplicity signatures to restrict canonical permutations; this chooses a definite ordering of the signature classes before minimizing among ties. It reproduces the previously checked degree-12 ledger as a regression. Compile with C++20 and run argument 14; nothing is printed on stdout. The stderr line is `k 14 mod 27 L 645120 seen 79682357 raw 134722`.

The remaining exact denominator lcms for degrees 16,18,20 are 10321920,185794560,3715891200, so their rooted working moduli are 27,243,243. At the last two precisions two-component graphs cannot be discarded just for disconnection: after rooting, their extra factor is only 81. Their component hom sums then need only be evaluated mod 3.

## An exact weighted total-degree test at all remaining working precisions

Use integer representatives 0,1,2 of the four ternary coordinates of each vertex. Regard B(a,b) as a function on eight such digits and interpolate it modulo 243, with degree at most two per digit. This is unique because the Vandermonde determinant on 0,1,2 is a unit. The exact interpolation calculation below gives the following maximum total degrees of nonzero coefficients at each valuation:

| Coefficient's 3-adic valuation | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Maximum total degree | 3 | 5 | 7 | 9 | 11 |
| Number at this valuation | 66 | 510 | 1446 | 1950 | 1390 |

Thus a coefficient of valuation v can buy at most 2v degrees above the mod-3 degree three. Let a rooted multigraph have b vertices and k edge copies, including any multiplicities. Then, for 1≤r≤5,

    3k < 8(b−1) − 2(r−1)  ⇒  R(G) ≡ 0 mod 3^r.

Indeed a product monomial of coefficient valuation v has degree at most 3k+2v. In summing over each of the 4(b−1) unrestricted digits, an exponent zero or odd contributes a multiple of three; only positive even exponents can contribute units. For such a monomial to contribute at precision r, at least 4(b−1)−(r−1−v) exponents would have to be positive even. Their degree alone would be at least 8(b−1)−2(r−1)+2v, contradicting the strict inequality. This proof does not presume independence among entries of B.

In particular the largest possible irreducible connected cores (eight, nine and ten vertices for degrees 16,18,20) disappear even at their respective full denominator precisions. A larger compiler can discard these cores before searching their isomorphisms.

## An additional exact contraction mod 3

Let A=B mod 3 and let E be its entrywise square (E_(ab)=A_(ab)^2). Besides A²=0, one has **AE=EA=0** as circulant matrix products. The convolution is a sum over four ternary coordinates of the product of the cubic odd symbol and its even square, of joint total degree at most nine. Summation retains only positive even exponents in all four summed coordinates, so the result is a polynomial of degree at most one in the free translate. It is odd and Frobenius invariant, hence an invariant linear form on W. Frobenius has no nonzero fixed vector on W: if x³−x lies in the constant line, telescoping its five conjugates forces it to be zero. Therefore Frobenius minus identity is onto W, and the invariant linear form is zero. This gives a local zero contraction whenever a row appears in just one odd and one even multiplicity edge at precision 3.

## Interpolation replay

Use the exact symbol S from x⁵−x+1 in [the earlier finite-field replay](PALEY-243-LINE-RANK-SCREEN.md), indexed by four ternary digits of the complement to the line of constants. The following compact check takes that integer array as its input.

```js
function weightedDegreeCheck(S){
  const mod=(x,n)=>(x%n+n)%n;
  const d=Array.from({length:81},(_,k)=>Array.from({length:4},()=>{let a=k%3;k=(k-a)/3;return a;}));
  const f=Array.from({length:6561},(_,h)=>{
    const a=h%81,b=(h-a)/81;
    return S[d[b].reduce((s,x,i)=>s+mod(x-d[a][i],3)*3**i,0)];
  });
  for(let w=1;w<f.length;w*=3)for(let h=0;h<f.length;h+=3*w)for(let j=0;j<w;j++){
    const i=h+j,z=f[i],u=f[i+w],v=f[i+2*w];
    f[i+w]=mod(122*(4*u-v-3*z),243);
    f[i+2*w]=mod(122*(v-2*u+z),243);
  }
  const max=[0,0,0,0,0], count=[0,0,0,0,0];
  for(let j=0;j<f.length;j++){
    let x=mod(f[j],243),v=0,D=0;
    if(!x)continue;
    while(x%3===0){x/=3;v++;}
    for(let i=j;i;i=Math.floor(i/3))D+=i%3;
    count[v]++;max[v]=Math.max(max[v],D);
    if(D>3+2*v)throw Error("weighted degree");
  }
  return {max,count};
}
```

The [seminar's distinction between a sparse exact test and stable phase recovery](https://app.slack.com/archives/C0CR5PHT4LR/p1796899276972249) prompted calculating an exact p-adic degree bound, rather than relying on the mod-3 leading symbol beyond its certified precision.
