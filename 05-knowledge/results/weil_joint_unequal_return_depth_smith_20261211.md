# Unequal return depths retain the shallower shift

2026-12-11. [Repeated clean returns](https://github.com/eliottcassidy2000/math/commit/dde5824aa543fb5db2ec95543e502ea4822bc067) transmit torsion even when the first-return profiles are clean. The [two-shift cyclotomic comparison](https://github.com/eliottcassidy2000/math/commit/33b00af63a78121883503561a85f7ecf54b70282) suggests asking what survives when *two different differences* are repeated at different depths. Here the object is the quotient by the **sum of the images**, not the obstruction to a common antecedent for two prescribed outputs.

## Integral reduction, with no permutation hypothesis

Write \(S_m(y)=1+y+\cdots+y^{m-1}\). Let \(u,v\ge1\), \(1\le r\le s\), \(g=\gcd(u,v)\), \(a=u/g\), \(b=v/g\), and \(z=x^g-1\). Then in \(\mathbb Z[x]\) the following ideals are equal:
\[
 \big((x^u-1)^r,(x^v-1)^s\big)
   = \big(z^r S_a(x^g)^r,z^s\big).
\]
Indeed \(S_a(y)\) and \(S_b(y)\) generate the unit ideal: the subtraction \(S_i-y^{i-j}S_j=S_{i-j}\) for \(i>j\) gives the subtractive Euclidean algorithm and ends at \(S_1=1\). Their respective powers \(r,s\) still generate the unit ideal, by expanding a sufficiently high power of a Bézout identity. The left-hand ideal is \((z^r S_a^r,z^s S_b^s)\); multiply the powered Bézout identity by \(z^s\) to get the inclusion of \(z^s\). The reverse inclusion of ideals follows from their generators.

Consequently on **any** abelian group with an endomorphism \(T\), the quotient by the two images depends on the deeper shift \(v\) only through \(g\). At equal depths it is precisely \(\operatorname{coker}(T^g-I)^r\). For three or more equal-depth shifts, iterate gcd. For units viewed as an abelian group the same statement holds multiplicatively for the product of images, with negative coefficients interpreted as inverses; no assertion about a single simultaneous preimage follows from it.

## The smaller Smith matrix on permutation lattices

On an \(H\)-cycle let \(k=\gcd(H,g)\), \(\ell=H/k\). The joint quotient is \(k\) identical copies of
\[
 \mathbb Z\ \oplus\
 \mathbb Z[z]/\big(z^{s-1}, S_\ell(1+z), z^{r-1}S_a(1+z)^r\big).
\]
To see this, restriction to \(T^g\) splits into \(k\) cycles of length \(\ell\). On each, the group ring is \(\mathbb Z[z]/(zS_\ell(1+z))\), with \(T^g=1+z\); all three relations on the quotient are visibly divisible by \(z\), so constants split off and cancellation of \(z\) presents the remaining abelian group. In \(\mathbb Z[z]/(z^{s-1})\) the constant coefficient of \(S_\ell(1+z)\) is \(\ell\), so its multiplication matrix is triangular with diagonal \(\ell\). The remaining abelian group is finite (trivial at \(s=1\)), described by two binomial matrices with only \(s-1\) rows instead of the original \(H\).

* At depths \((1,2)\) the finite part per cycle is \(\mathbb Z/\gcd(\ell,a)\). Thus two individually clean first returns can conceal a joint defect if one is repeated: on \(H=6\), shifts \(2,3\) give no torsion at depths \((1,1)\) but give \(\mathbb Z/2\) at \((1,2)\); assigning the lower depth to shift 3 gives \(\mathbb Z/3\) instead.
* At depths \((2,3)\) put \(d=\gcd(\ell,a^2)\), \(e=\gcd(d,\binom{\ell}{2})\). The finite part per cycle is \(\mathbb Z/e\oplus\mathbb Z/(\ell d/e)\). Indeed in basis \(1,z\), the relations are \((\ell,\binom\ell2),(0,\ell),(0,a^2)\). The first determinantal divisor is \(e\), the second \(\ell d\). A length-four cycle with shifts \(2,1\) thus gives \(\mathbb Z/2\oplus\mathbb Z/8\), whereas using shift \(1\) at depth two gives just \(\mathbb Z/4\); lengths and rational rank alone miss the difference.

This computes the linear joint image, including clean local permutation blocks of cyclotomic lattices and copies arising from a palette rotation. It does not classify an integral lattice from its rational spectrum, identify shallow norm marks, prove an absolute shtuka exists, or solve a Fermat-prime or Keller question.

## Three archive tests

1. [Unit-wrap Hamilton boundary](https://github.com/eliottcassidy2000/math/commit/2990a9bbae1539a6a4edf27d76d13f352d92527c): fusing adjacent positions suggests replacing a pair of clocks by their orbit under the gcd shift; the exact cycle length is \(\ell=H/\gcd(H,g)\).
2. [Private endpoints of Sidon gaps](https://github.com/eliottcassidy2000/math/commit/39bd97cd998908a343f953c918fbde699c0226ac): swapping which endpoint is private suggests swapping the depth assignment without changing the clocks. The length-six example changes the defect prime from 2 to 3.
3. [Rule 30 simultaneous two-wing fibers](https://github.com/eliottcassidy2000/math/commit/4c7af1b3c84e01a0c6b98cc483988f353361ed3c): the single-wing clocks do not specify the joint readout. The test here is stronger in one precise way: even when first-return cokernels on both individual wings and their sum are free, unequal depth can retain a nonzero mixed charge. This is a diagnostic analogy, not a reduction of Rule 30 to this module.

## Exact replay

The full matrices are built by repeated cyclic differences of the basis vector and diagonalized with integer row and column operations. Their ranks and torsion invariant factors are compared against the small presentation across 5,824 cases, with the two example bands tested through their closed forms. A zero in a cyclic order is never used; order-one summands are omitted.

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), abs=z=>z<0n?-z:z;
function diagonal(A) {
  const n=A.length,m=A[0].length,out=[];
  for(let k=0;k<n&&k<m;k++){
    let i=k,j=k;
    while(i<n && !A[i].slice(k).some(Boolean))i++;
    if(i===n)break;
    j=A[i].findIndex((v,l)=>l>=k&&v);
    [A[i],A[k]]=[A[k],A[i]];
    for(const row of A)[row[j],row[k]]=[row[k],row[j]];
    for(;;){
      let restart=false;
      for(let i=k+1;i<n;i++) if(A[i][k]){
        const q=A[i][k]/A[k][k];
        for(let j=k;j<m;j++) A[i][j]-=q*A[k][j];
        if(A[i][k]){[A[i],A[k]]=[A[k],A[i]];restart=true;break;}
      }
      if(restart)continue;
      for(let j=k+1;j<m;j++) if(A[k][j]){
        const q=A[k][j]/A[k][k];
        for(let i=k;i<n;i++) A[i][j]-=q*A[i][k];
        if(A[k][j]){
          for(const row of A)[row[j],row[k]]=[row[k],row[j]];
          restart=true;break;
        }
      }
      if(!restart)break;
    }
    out.push(abs(A[k][k]));
  }
  return out;
}
function canon(D){
  D=D.filter(x=>x>1n);
  const g=(a,b)=>b?g(b,a%b):a;
  for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
    const d=g(D[i],D[j]); D[j]=D[i]*D[j]/d; D[i]=d;
  }
  return D.filter(x=>x>1n).join(",");
}
function cols(n,h,d) {
  let v=Array(n).fill(0n);v[0]=1n;
  for(let j=0;j<d;j++)v=v.map((c,i)=>v[(i-h%n+n)%n]-c);
  return Array.from({length:n},(_,i)=>v.map((_,j)=>v[(i-j+n)%n]));
}
const small=(l,a,r,s)=>{
  if(s===1)return [];
  if(r===1&&s===2)return [BigInt(gcd(l,a))];
  if(r===2&&s===3){
    const d=gcd(l,a*a),e=gcd(d,l*(l-1)/2);
    return [BigInt(e),BigInt(l*d/e)];
  }
  const k=s-1,z=Array(k).fill(0n);z[0]=1n;
  function mul(f,g){return f.map((_,i)=>f.slice(0,i+1).reduce((h,c,j)=>h+c*g[i-j],0n));}
  function S(n){return z.map((_,i)=>{let x=1n;for(let j=0;j<=i;j++)x=x*BigInt(n-j)/BigInt(j+1);return x;});}
  const f=S(l);let g=z;for(let i=0;i<r;i++)g=mul(g,S(a));
  const M=z.map((_,i)=>z.map((_,j)=>i>=j?f[i-j]:0n).concat(z.map((_,j)=>i>=j+r-1?g[i-j-r+1]:0n)));
  return diagonal(M);
};
let count=0;
for(let H=1;H<=13;H++)for(let u=1;u<=8;u++)for(let v=1;v<=8;v++)
for(const [r,s] of [[1,1],[1,2],[1,4],[2,2],[2,3],[2,5],[3,4]]){
  const base=gcd(u,v), k=gcd(H,base);
  const expected=Array.from({length:k},()=>small(H/k,u/base,r,s)).flat();
  const X=cols(H,u,r),Y=cols(H,v,s);
  const inv=diagonal(X.map((row,i)=>row.concat(Y[i])));
  if(H-inv.length!==k || canon(inv)!==canon(expected))throw Error([H,u,v,r,s,canon(inv),canon(expected)]);
  count++;
}
if(count!==5824)throw Error(count);
```
