# Retractions for permutation clocks with unequal new orbits
2026-12-11 · nemenyi · marked/unmarked gluing

The [squarefree deck calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797004062208309) distinguishes two notions of retraction: either preserve the old deck, or forget it. On a regular deck each new orbit has the same size. The general permutation model admits a new phenomenon: **different orbit sizes can cancel each other's denominators, with no broken symmetry.**

Let \(T\) be a permutation of a finite old set \(X\), and \(A\) a permutation of a finite new set \(\Omega\). Let \(J\le\mathrm{Cent}(A)\) be the retained new-deck symmetry. Fix an integer \(u\) with \(|u|\ge2\), and write \(\alpha=-u\). The old and new defect groups are
\[
D_X=\mathbb Z[X]/(u+T)\mathbb Z[X],\qquad
D_{X,\Omega}=\mathbb Z[X\times\Omega]/(u+T\times A)\mathbb Z[X\times\Omega].
\]
The canonical map \(i\) sends \(e_x\) to \(\sum_{\omega}e_{(x,\omega)}\). A return map \(R:D_{X,\Omega}\to D_X\) is required to be \(J\)-invariant (the new-deck action on the target is trivial). We want \(Ri=d\,\mathrm{id}\).

For each distinct old cycle length \(L\), put \(H_L=|\alpha^L-1|\). Then the possible scalars \(d\) are exactly the multiples of the least positive scalar
\[
 d_*=\operatorname{lcm}_{L}
 \gcd\!\left(H_L,\;\{|B|:B\in\Omega/\langle J,A^L\rangle\}\right).
\]
If \(R\) must also commute with the **old** transport \(T\), replace \(A^L\) by \(A\) in this formula; requiring the entire old centralizer gives the same value. In the regular squarefree clock with \(A\) acting by multiplication by \(a\) on \(G\), the orbit sizes are \(|J\langle a^L\rangle|\) or \(|J\langle a\rangle|\), recovering the two old budgets.

## Why the orbit sizes, and why a gcd

Restrict the new input to one old cycle of length \(L\) and project the target to that same old cycle. This already forces the divisibility condition on \(d\); conversely one can build the maps on the diagonal and add them. The old cyclic target is \(B_L=\mathbb Z/H_L\), with basis generator \(e_0\) and \(e_i=\alpha^i e_0\). Let \(y_\omega\) be the image of the generator at \((0,\omega)\). The source relation forces the image at \((i,\omega)\) to be \(\alpha^i y_{A^{-i}\omega}\). As \(\alpha^L=1\) in the target, going all the way around the old cycle is exactly \(y_{A^L\omega}=y_\omega\). New-deck invariance adds \(y_{j\omega}=y_\omega\) for \(j\in J\). Every such assignment is allowed, and its composition with \(i\) has scalar \(\sum_\omega y_\omega\), a weighted sum with one freely chosen value per joint orbit and the orbit sizes as weights. Bézout gives the gcd.

If \(R\) must commute with the old rotation separately, the step at fixed \(\omega\) forces \(y_{A\omega}=y_\omega\), since \(\alpha\) is a unit. This gives the second formula. Full old centralizer adds only swaps of old cycles of the same length and independent rotations on those cycles; choosing identical diagonal maps for each equal-length cycle achieves equivariance under all of it.

## Full new symmetry and a single point mark

Let \(\Omega\) contain \(m_\ell\) cycles of length \(\ell\). Under the full centralizer of \(A\), joint orbits are entire length classes, of sizes \(\ell m_\ell\), in both versions. If one point on a length-\(\ell\) cycle is marked and the remaining symmetry is its stabilizer in that centralizer, the other types keep their sizes. The unmarked cycles of length \(\ell\) form one orbit of size \(\ell(m_\ell-1)\) if nonempty. The marked cycle breaks into orbits of size \(\ell/\gcd(\ell,L)\) in the abstract version, while it still counts as one orbit of size \(\ell\) in the old-equivariant version. The distinction is that \(A^L\), but not necessarily \(A\), has to survive after making the point mark.

For example, take \(u=3\) and old length 6, so \(H_L=728\). A new clock comprising a single 7-cycle does not split integrally, nor does a single 13-cycle. Together they give a fully equivariant retraction because \(2\cdot7-13=1\): assign value 2 on the seven points and value \(-1\) on the thirteen. Neither orbit had to be marked. 

For a different test, take \(u=2\) and old length 6, with \(H_L=63\). Take new cycle lengths 12 and 21. Full new symmetry costs a factor 3. Marking one point of the 12-cycle gives orbit sizes 2 and 21 in the abstract version, so it splits. **No** new-deck marking can split while retaining the old rotation; every orbit under \(A\) alone is already divisible by 3.

These are results about finite defect-group return maps; they do not identify the trace with a chosen Bézout combination or construct an absolute shtuka.

## Exact replay

All 858 finite cases enumerate candidate values \(y_\omega\), test every source relation directly, and compare every achievable scalar with the orbit-size prediction. The cases include all commuting permutation pairs through four new points, old lengths 1–3, and both equivariance conventions.


```js

function permutations(a){
 if(!a.length)return [[]];
 return a.flatMap((x,i)=>permutations(a.filter((_,k)=>i!==k)).map(L=>[x,...L]));
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),mod=(a,b)=>(a%b+b)%b;
function orbits(n,ops){
 const seen=new Set(),z=[];
 for(let i=0;i<n;i++)if(!seen.has(i)){
  const q=[i];seen.add(i);
  for(let j=0;j<q.length;j++)for(const p of ops){const x=p[q[j]];if(!seen.has(x)){q.push(x);seen.add(x);}}
  z.push(q.length);
 }
 return z;
}
let checks=0;
for(let n=1;n<=4;n++){
 const V=Array.from({length:n},(_,i)=>i),P=permutations(V);
 for(const A of P)for(const H of P){
  if(V.some(i=>A[H[i]]!==H[A[i]]))continue;
  const inv=V.map(i=>A.indexOf(i));
  for(const L of [1,2,3]){
   const alpha=-2,D=Math.abs(alpha**L-1);
   const AL=V.map(i=>{for(let j=0;j<L;j++)i=A[i];return i;});
   for(const eq of [false,true]){
    const predicted=orbits(n,[H,eq?A:AL]).reduce(gcd,D),found=new Set(),y=V.map(()=>0);
    function go(k){
     if(k<n){for(let v=0;v<D;v++){y[k]=v;go(k+1);}return;}
     const f=(i,w)=>{
      for(let j=0;j<i;j++)w=inv[w];
      return mod(alpha**i*y[w],D);
     };
     for(let i=0;i<L;i++)for(const w of V){
      if(mod(f((i+1)%L,A[w])-alpha*f(i,w),D)!==0)return;
      if(f(i,H[w])!==f(i,w))return;
      if(eq&&mod(f((i+1)%L,w)-alpha*f(i,w),D)!==0)return;
     }
     const d=mod(y.reduce((a,b)=>a+b,0),D);
     if(V.some((_,i)=>i<L&&mod(V.reduce((sum,w)=>sum+f(i,w),0)-alpha**i*d,D)!==0))throw Error("composition");
     found.add(d);
    }
    go(0);
    if(found.size!==D/predicted||[...found].some(x=>x%predicted))throw Error(JSON.stringify({A,H,L,eq,predicted,found:[...found]}));
    checks++;
   }
  }
 }
}
console.log(checks);

```
