# The ramified cubic clock: exact 3-primary Smith factors and a sharp shift law

**PROVED as a finite reciprocal-clock result.** This extends the [equal-depth cubic thickening](ramanujan_composite_clock_equal_power_cubic_overlap_20261211.md) on the branch where the two nonzero shift residues are opposite modulo three. It retains the conductor condition between the branches instead of taking an additive or rational direct product. It does not construct an absolute shtuka.

Let \(\Phi=1+X+X^2\), \(N=3h\), and let the two reciprocal reads both have depth \(m\ge2\). Their common ring is \(\mathbb Z[X]/(\Phi^m,X^N-1)\) by the equal-depth result. Write \(n=m-1\) and \(k=v_3(h)\). We describe the **torsion** at 3; the free additive rank two is not included in the lists below.

* **\(k=0\), any \(n\):** one cyclic factor of order \(3^n\).
* **\(k=1\), any \(n\):** form six exponents for the length-\(2n\) quotient of a totally ramified degree-six DVR: write \(2n=6q+r\), \(0\le r<6\), and use \(6-r\) copies of \(q\) and \(r\) of \(q+1\). Lower one largest exponent by one, then append \(n+1\). Omit zeros.
* **Every \(k\ge1\), \(n\le9\):** pad the \(k=1\) list by zero exponents to length \(2n\), then add \(k-1\) to every exponent. In particular the entire 3-primary list is determined through read depth ten. For example, at read depth five and \(k=1\) the padded list is \(0,1,1,1,1,1,2,5\); at \(k=2\) it is \(1,2,2,2,2,2,3,6\).

More generally the following is a sharp assertion about the **marked relation lattices**, stronger than just counting nonzero factors. Put \(S_n=\mathbb Z_3[X]/\Phi^n\) and
\[
 L_k=\frac{X^{3^{k+1}}-1}{\Phi}\,S_n .
\]
Then \(L_{k+1}=3L_k\) if and only if \(n\le3^{k+1}\). Consequently all \(2n\) padded exponents shift by one at every step at or beyond that threshold.

## 1. The torsion presentation and the sharp lattice criterion

The kernel of reduction to \(\mathbb Z_3[X]/\Phi\) is isomorphic as a module to \(S_n/G_hS_n\), where \(G_h=(X^{3h}-1)/\Phi\), by multiplication by \(\Phi\). The prime-to-three part of \(h\) multiplies \(G_h\) by a unit: the geometric sum evaluates to that prime-to-three part at a primitive cube root, and the \(\Phi\)-ideal is nilpotent in \(S_n\). At \(k=0\) the remaining \(G_1=X-1\), so evaluation at \(X=1\) gives the claimed \(3^n\).

Each \(G_{3^k}\) acts injectively on \(S_n\): on every \(\Phi\)-graded piece it is multiplication by the nonzero element \(3^k(\zeta_3-1)\). Now
\[
 \frac{G_{3^{k+1}}}{G_{3^k}}=\Phi_{3^{k+2}}(X)
   \equiv (X-1)^{2\cdot3^{k+1}}\pmod3.
\]
Since \(S_n/3S_n=\mathbb F_3[X]/(X-1)^{2n}\), the cyclotomic factor belongs to \(3S_n\) exactly at the stated threshold. When divisible by three, its quotient by three is a unit: modulo \(\Phi\) it evaluates to 1, and \(\Phi\) is nilpotent. Injectivity of \(G_{3^k}\) also gives the converse by cancelling it from the equality of marked lattices. Scaling a full-rank lattice by three increases all padded Smith exponents by one. Starting at \(k=1\) the shift already holds for \(n\le9\).

The same argument works on an unramified cubic branch at a prime \(\ell\ne3\), with local chart \(\mathcal O[t]/t^n\) and torsion relation \(F_j=((1+t)^{\ell^j}-1)/t\). Then \(F_{j+1}S=\ell F_jS\) holds **exactly** when \(n\le(\ell-1)\ell^j\), since the new cyclotomic factor reduces to \(t^{(\ell-1)\ell^j}\) and has constant term \(\ell\). This is a lattice comparison at every \(j\), not an inference from the annihilator alone.

## 2. The entire first ramified case

For \(k=1\), the presentation \(S_n/G_3S_n\) can be computed in the reverse order. Put \(z=X-1\) and \(B=\mathbb Z_3[z]/\Phi_9(1+z)\), with uniformizer \(\pi=z\). The polynomial \(\Phi_9(1+z)\) is Eisenstein of degree six (its constant term is 3 and modulo three it is \(z^6\)). The quotient by \(G_3=z\Phi_9(1+z)\) is the exact pullback
\[
                       \mathbb Z_3\times_{\mathbb F_3} B.                 \tag{1}
\]
Indeed the sum of the two ideals is \((z,3)\); their intersection is their product, because \(\Phi_9(1)=3\ne0\) in \(\mathbb Z_3\). This is where the marked local gluing matters. Treating them as a direct sum would leave the wrong Smith list.

On (1), multiplication by \(\Phi^n\) is multiplication by \((3^n,\beta^n)\), with \(\beta=3+3\pi+\pi^2\) of \(\pi\)-valuation two. Write a pair as \((x,x+y)\) with \(y\in\pi B\). The matrix in these coordinates acts by
\[
       (x,y)\longmapsto(3^n x,\ (\beta^n-3^n)x+\beta^n y).
\]
The second row yields the group \(B/\pi^{2n}\) and the first generator is glued to it by the single relation \(3^n e+w=0\), where \(w\) is the image of \((\beta^n-3^n)/\pi\) after identifying \(\pi B\) with \(B\). Its valuation is exactly \(2n-1\): \(\beta^n\) has valuation \(2n\), strictly below the valuation \(6n\) of \(3^n\). Thus \(w\) is a nonzero element of order three in the last \(\pi\)-layer.

The additive Smith list of \(B/\pi^{2n}\) follows from \((3)=(\pi^6)\) and the one-dimensional residue layers. Its largest exponent is \(e_0=\lceil 2n/6\rceil\). The element \(w\) is divisible by \(3^{e_0-1}\) and not zero. Hence only the longest cyclic factors can carry it, and a change of generators among those factors sends it to \(3^{e_0-1}\) times one of their generators. The remaining two-generator presentation has relations \(3^{e_0}y=0,\ 3^n e+3^{e_0-1}y=0\). Its two exponents are \(e_0-1,n+1\) by the least-entry valuation and determinant. This proves the first ramified list and shows explicitly which invariant factor the conductor relation moves.

This also agrees with the earlier torsion order and with the largest-exponent test. [A concurrent all-level Smith recurrence](https://github.com/eliottcassidy2000/math/commit/95adb75faf6eb3ff81db7c065a013e20ce5f900a) computes the module beyond this window as well. The closed form here makes the first conductor move explicit, and the sharp equality of marked lattices needs no evaluation of that recurrence. The next nontrivial regime for a closed formula is \(n>9\) and \(k\ge2\), where the next ramified branch is no longer glued through just a scalar residue relation.

## 3. Exact replay

Run the following with Node.js. It constructs the independent multiplication matrix for \(G_h=(X-1)\sum_{i=0}^{h-1}X^{3i}\) modulo \(\Phi^n\), using modular BigInt pivots at 3. It checks 56 classified cases, 50 shift comparisons, 76 comparisons removing a prime-to-three clock part, and independent agreement with the all-level recurrence on those same 76 matrices.

```js
const ZERO=0n, ONE=1n;
function inv(a,m){let x=1n,y=0n,b=m;while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return (x%m+m)%m;}
function smith3(n,h){
  const cap=n+12, M=3n**BigInt(cap), mod=a=>(a%M+M)%M;
  let F=[ONE];for(let j=0;j<n;j++){
    const G=Array(F.length+2).fill(ZERO);
    F.forEach((v,i)=>{G[i]+=v;G[i+1]+=v;G[i+2]+=v});F=G;
  }
  const d=2*n, xmul=v=>{const a=v[d-1];return [ZERO,...v.slice(0,-1)].map((x,i)=>mod(x-a*F[i]));};
  let a=Array(d).fill(ZERO);a[0]=ONE;
  let g=Array(d).fill(ZERO);
  for(let j=0;j<h;j++){
    const b=xmul(a);
    g=g.map((x,i)=>mod(x+b[i]-a[i]));
    a=xmul(xmul(b));
  }
  const A=[];for(let j=0;j<d;j++){A.push(g);g=xmul(g);}
  const v=x=>{if(!x)return cap;let s=0;while(x%3n===0n){s++;x/=3n;}return s;};
  const list=[];
  for(let i=0;i<d;i++){
    let k=i,l=i,min=cap;
    for(let p=i;p<d;p++)for(let q=i;q<d;q++){
      const w=v(A[p][q]);if(w<min){min=w;k=p;l=q;}
    }
    if(min===cap)throw Error("precision");
    [A[i],A[k]]=[A[k],A[i]];
    A.forEach(row=>{[row[i],row[l]]=[row[l],row[i]];});
    const D=3n**BigInt(min), inv0=inv(A[i][i]/D,M/D);
    for(let p=i+1;p<d;p++){
      const r=(A[p][i]/D*inv0)%(M/D);
      for(let q=i;q<d;q++)A[p][q]=mod(A[p][q]-r*A[i][q]);
    }
    list.push(min);
  }
  return list;
}
function predicted(n,k){
  if(k===0)return [...Array(2*n-1).fill(0),n];
  const q=Math.floor(n/3),r=2*n%6;
  const a=[...Array(6-r).fill(q),...Array(r).fill(q+1)];
  a[5]--; a.push(n+1);
  if(n<=3) return [...Array(2*n-1).fill(k),k+n];
  return a.concat(Array(2*n-a.length).fill(0)).map(x=>x+k-1).sort((x,y)=>x-y);
}
function idx(k,s,n){
  if(s<=0)return 0;
  if(k===0)return Math.max(0,s-n);
  return idx(k-1,s-1,n)+Math.max(0,(2*s+1)*3**k-2*n-2);
}
let cases=0,periodChecks=0,recurrenceChecks=0;
for(let n=1;n<=19;n++)for(let k=0;k<4;k++){
  const l=smith3(n,3**k);
  for(let s=1;s<=n+k+2;s++)if(l.filter(z=>z>=s).length!==3**(k+1)-2-idx(k,s,n)+idx(k,s-1,n))throw Error("recurrence");
  recurrenceChecks++;
  if(l.join()!==smith3(n,2*3**k).join())throw Error("unit clock part mattered");
  if(k<2||n<=9){
    if(l.join()!==predicted(n,k).join())throw Error(JSON.stringify([n,k,l,predicted(n,k)]));
    cases++;
  }
  if(n<=3**(k+1)){
    if(l.map(x=>x+1).join()!==smith3(n,3**(k+1)).join())throw Error("plateau shift");
    periodChecks++;
  }
}
console.log({cases,periodChecks,unitClockChecks:76,recurrenceChecks});
```
