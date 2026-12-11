# Exact Smith recursions for every equal-depth cubic clock

2026-12-11. **Proved:** the entire additive Smith list of Ramanujan's common ring
\[
 \mathbb Z[X]/\bigl(X^{3h}-1,\Phi_3(X)^m\bigr)
\]
at every prime, length and equal depth, using scalar rank recursions. The same calculation gives the full list of every binomial block in [Lagrange's repeated-return compression](https://github.com/eliottcassidy2000/math/commit/dde5824aa543fb5db2ec95543e502ea4822bc067), including arbitrary deep dyadic blocks. It extends the [short binomial band](https://github.com/eliottcassidy2000/math/commit/7047307353394f017d1c1313c320d2c45598c4f9), [Ramanujan's equal-power reduction](https://github.com/eliottcassidy2000/math/commit/ed405cf91930c0693af50021c287af7497473ce) and [Parmenides's exponent bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797007311114999). [Weil's concurrent proof](https://github.com/eliottcassidy2000/math/commit/95adb75faf6eb3ff81db7c065a013e20ce5f900a) independently computes the wild 3-primary list; the all-depth prime-away-from-3 recursion, including 2, is the complementary result.

This is an additive classification. It does not replace the ring's nonsplit section test, the unequal-depth dependence on the derivative valuation in [Nemenyi's normal form](https://github.com/eliottcassidy2000/math/commit/6116519f164826a2c34814841a7472eb29683f35), or an analytic/global descent assertion.

## 1. Readout formulas

Put \(d=m-1\). For a finite \(p\)-primary module \(T\), write \(S(k)=\log_p|T/p^kT|\) and \(S(0)=0\). Its number of Smith exponents at least \(k\) is \(S(k)-S(k-1)\); thus the following give the entire list.

**Binomial blocks, any prime \(p\).** Let \(U_s(d,k)\) be this readout for
\[
 \mathbb Z_p[y]/\bigl(y^d,((1+y)^{p^s}-1)/y\bigr).
\]
Set \(U_0(d,k)=U_s(d,0)=0\). For \(s,k\ge1\) put \(g=p^{s-1}-1,\ e=(p-1)p^{s-1}\). Then
\[
 U_s(d,k)=
 \begin{cases}
 d+U_{s-1}(d,k-1),&d\le e,\\
 (g+e)k-\max(0,ek+g-d),&d>e,\ ek\le d+g,\\
 d+U_{s-1}(d,k-1),&d>e,\ ek>d+g.
 \end{cases}
\]
For the cubic ring at \(p\ne3\), use \(2U_{v_p(3h)}(d,k)\). The factor two counts the total unramified cubic degree; inert and split coefficient sectors give the same additive multiplicity. For the binomial blocks themselves the factor two is not present.

**The wild cubic prime.** Let \(V_s(d,k)\) give the 3-primary readout with \(s=v_3(h)\); set \(V_0(d,k)=\min(d,k)\), \(V_s(d,0)=0\). Put \(g=3^s-2,\ e=2\cdot3^s,\ v=2d\). Then for \(s,k\ge1\)
\[
 V_s(d,k)=
 \begin{cases}
 2d+V_{s-1}(d,k-1), & d\le 3^s,\\
 (g+e)k-\max(0,ek+g-v), & d>3^s,\ ek\le v+g,\\
 v+V_{s-1}(d,k-1), & d>3^s,\ ek>v+g.
 \end{cases}
\]
For example \(s=1,d=4\) gives five exponents 1, one exponent 2, and one exponent 5. These are the torsion factors; the full equal-depth ring has an additional free additive rank two. Depth \(m=1\) has no torsion.

## 2. The common finite gluing calculation

In either case a largest Eisenstein cyclotomic factor has degree \(e\), lower monic product \(G\) has degree \(g\), and their product ring is
\[
 A_{\mathrm{new}}=A\times_{R_0}\mathcal O,\qquad
 R_0=A/pA=\mathcal O/\pi^g,\qquad A=\mathbb Z_p[y]/G .
\]
Here \(y\) maps to the uniformizer \(\pi\) in the top branch, and \(R_0=\mathbb F_p[y]/y^g\). Indeed the top factor reduces to \(p\) modulo \(G\); in the top field \(G\) has valuation \(g\). For the tame binomial case this follows from \(G=((1+y)^{p^{s-1}}-1)/y\), and for the wild case from \(G=(X^{3^s}-1)/\Phi_3(X)\) at a primitive \(3^{s+1}\)-st root, where the numerator has valuation \(3^s\) and \(\Phi_3\) has valuation two. The polynomial ideals intersect in their product by monicity and coprimality over the fraction field, giving the fiber product. When \(g=0\), the lower and common rings are zero.

Let \(z\) be the element by which we multiply, of top valuation \(v\). The desired \(S(k)\) is the log kernel size of multiplication by \(z\) on \(A_{\mathrm{new}}/p^k\), because a square endomorphism of a finite group has kernel and cokernel of equal size. A kernel element is a pair \((a,b)\) satisfying **both** input gluing and post-division gluing:
\[
 \bar a=\bar b,\qquad (za/p^k,zb/p^k)\in A_{\mathrm{new}}.
\]

If \(ek>v+g\), write \(w=ek-v>g\). Top integrality forces \(b\in\pi^w\mathcal O\); input gluing then forces \(a\in pA\). Put \(a=p a'\). Lower integrality restricts \(a'\) by \(z a'\in p^{k-1}A\), an index \(p^{g(k-1)-S_{\mathrm{old}}(k-1)}\). After choosing it, post-division gluing prescribes one class of \(b/\pi^w\) modulo \(\pi^g\), since the corresponding top multiplier is a unit. The combined index in the ungrafted product is \(p^{g+g(k-1)-S_{\rm old}(k-1)+w+g}\); divide by \(p^g\), the index of the glued lattice. Subtracting the resulting index exponent from \((g+e)k\) gives \(v+S_{\mathrm{old}}(k-1)\).

## 3. Complete the binomial case, including 2

The top factor is \(\Phi_{p^s}(1+y)\), the lower one is \(G\) above, and \(z=y^d\), so \(v=d\). For \(d\le e\), the top factor is \(p\) times a unit modulo \(y^d\), since it reduces to \(y^e\) modulo \(p\) and has constant term \(p\). Its removal adds one to each of the \(d\) Smith exponents including the units. This gives the first branch.

For \(d>e\), only \(ek\le d+g\) remains. Here \(e>g\), and \(y^g\in pA\) if \(g>0\).
* If \(d\ge ek\), put \(w=d-ek\ge0\). Lower \(y^d/p^k=(y^g/p)^k y^{d-gk}\) is integral and reduces to a multiple of \(y^{w+(e-g)k}\). Top \(y^d/p^k\) reduces to \(y^w\) times a unit in \(R_0\), or zero if \(w\ge g\). Comparing them against the common input residue thus forces exactly \(b\in\pi^{\max(0,g-w)}\mathcal O\), giving that index exponent in the glued lattice.
* If \(ek-g\le d<ek\), put \(w=ek-d\), so \(0<w\le g\). Restrict to \(b=\pi^w b'\) (index \(p^w\) in the glued lattice), and write \(a=y^w c+p a'\) with \(c\) lifting the residue of \(b'\) in \(R_0\). Lower division by \(p^k\) is legal: \(y^{ek}/p^k\) and \(y^d/p^{k-1}\) are integral by \(y^g\in pA\), and both reduce to multiples of \(y\). In fact their remaining degrees are at least \((e-g)k\) and \((e-g)k+g-w\), respectively. The top post-division read is a unit times \(\bar b'\); the lower read is a strictly positive-degree multiple of \(\bar b'\), plus a known multiple of \(\bar a'\). Their difference has a unit coefficient on \(\bar b'\). For every \(\bar a'\) it imposes exactly one value of \(\bar b'\) in the common ring, giving a further index \(p^g\).

In both cases the index exponent is exactly \(\max(0,ek+g-d)\), proving the middle branch. This proof does not require \(p\) odd: the nonzero-degree term in the lower ring, not a division by \(p-1\), is what ensures the comparison is invertible.

## 4. Complete the wild cubic case

Cancel one copy of \(\Phi_3\) to obtain the torsion presentation \(\mathbb Z_3[X]/(D^d,G_s)\), \(D=\Phi_3(X)\) and \(G_s=(X^{3^{s+1}}-1)/D\); prime-to-3 factors of the clock length contribute a unit near \(X=1\). The case \(s=0\) leaves \(X-1\), and \(D(1)=3\). The top factor for \(s\ge1\) is \(\Phi_{3^{s+1}}(X)=3+3U+U^2\) with \(U=X^{3^s}-1\). Modulo 3, \(U^2=(X-1)^{2\cdot3^s}\), so for \(d\le3^s\) the top factor is divisible by 3 in the degree-\(2d\) monic quotient by \(D^d\). The quotient is a unit: evaluate the monic remainder at \(X=1\) after division by 3, giving \(1\bmod3\) for \(d\ge2\); at \(d=1\) the remainder is exactly 3. This proves the first branch by shifting all \(2d\) exponents.

Now \(d>3^s\) and \(ek\le v+g\). In the lower ring \(D\bmod3=y^2\), so \(D^{\lceil g/2\rceil}\in3A\). We have \(d\ge(k+1)\lceil g/2\rceil\): for \(k=1\) use \(d>3^s\); for \(k\ge2\) use \(2d\ge ek-g\) and \(ek-g\ge(k+1)(3^s-1)\). Thus the lower post-division read is zero modulo 3 for every input. The top post-division read must vanish modulo \(\pi^g\), an index exactly \(3^{\max(0,ek+g-v)}\), since the lower input can always be chosen to match the top input. This gives the middle branch, and the high-\(k\) computation in §2 gives the last one.

## Marked dictionary and archive draws

The two pieces must be imposed on one shared cyclic labeling, rather than independently counting their exponents. This is the same distinction between shared versus private reads that the Paley overlap discussion exposed; it is an arithmetic module calculation, not a theorem about unmarked A000568 classes.

* [March perpendicular embedding](https://github.com/eliottcassidy2000/math/commit/4a2f81d60a79bbd234e85e848f2dfb07f0dacf80) distinguished within-fiber variation from cross-fiber connections. Here the residue match is the actual connection, and before/after matching contributes explicitly to the index.
* [August slack-phase corner fiber product](https://github.com/eliottcassidy2000/math/commit/8cc70135fe4f0dc098bf14894bf58c3030a1ef7c) suggested keeping the shared coordinate instead of two marginal readouts. Here the shared coordinate is the full truncated residue ring, not one phase bit.
* [October conductor defect endpoints](https://github.com/eliottcassidy2000/math/commit/60e2c9fba8aecc57f7dff9ac360112235955f4c6) separated defect lengths from mere rank. The multipliers \(S(k)-S(k-1)\) recover the entire elementary-divisor list, not just the largest factor.

## Exact replay

Wild and binomial cases use independent monic presentation matrices followed by modular Smith elimination. Both presentation sizes are used, including prime-to-3 clock multipliers in the wild tests and deep binary blocks in the binomial tests.

```js
function predicted(d,s,k){
 if(k===0)return 0;
 if(s===0)return Math.min(d,k);
 const H=3**s;
 if(d<=H)return 2*d+predicted(d,s-1,k-1);
 const g=H-2,e=2*H,v=2*d;
 if(e*k<=v+g)return (g+e)*k-Math.max(0,e*k+g-v);
 return v+predicted(d,s-1,k-1);
}
function mulModRing(a,b,G,P){
 const n=G.length-1,c=Array(2*n-1).fill(0n),mod=x=>(x%P+P)%P;
 for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[i+j]+=a[i]*b[j];
 for(let i=c.length-1;i>=n;i--){const x=mod(c[i]);if(x)for(let j=0;j<n;j++)if(G[j])c[i-n+j]-=x*G[j];}
 return c.slice(0,n).map(mod);
}
function divide(A,B){
 let a=A.slice(),q=Array(a.length-B.length+1).fill(0n);
 for(let i=a.length-1;i>=B.length-1;i--){
   const k=i-(B.length-1);q[k]=a[i];for(let j=0;j<B.length;j++)a[k+j]-=q[k]*B[j];
 }
 if(a.some(x=>x))throw Error('nonzero remainder');return q;
}
function vals(A,p,cap){
 const P=p**BigInt(cap),mod=x=>(x%P+P)%P;
 const val=x=>{if(!x)return cap;let j=0;while(x%p===0n){x/=p;j++}return j;};
 function inv(a,m){let b=m,x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('nonunit');return (x%m+m)%m;}
 const n=A.length,out=[];
 for(let i=0;i<n;i++){
  let k=cap,r=i,c=i;
  find:for(let s=i;s<n;s++)for(let t=i;t<n;t++)if(val(A[s][t])<k){k=val(A[s][t]);r=s;c=t;if(!k)break find;}
  if(k===cap)throw Error('precision');
  [A[i],A[r]]=[A[r],A[i]];for(const row of A)[row[i],row[c]]=[row[c],row[i]];
  const f=p**BigInt(k),u=inv(A[i][i]/f,P/f);out.push(k);
  for(let s=i+1;s<n;s++){const q=A[s][i]/f*u%(P/f);if(q)for(let t=i+1;t<n;t++)A[s][t]=mod(A[s][t]-q*A[i][t]);}
 }
 return out;
}
let boxes=0, comparisons=0;
for(const s of [0,1,2,3])for(const c of [1,2,4]){
 const N=c*3**(s+1),g=Array(N+1).fill(0n);g[0]=-1n;g[N]=1n;
 const G=divide(g,[1n,1n,1n]);const n=G.length-1;
 const depths=s<=1?Array.from({length:37},(_,i)=>i+1):[1,2,3,4,6,8,9,10,12,17,24,26,27,28,31,37,50,60];
 for(const d of depths){
  const cap=d+s+2,P=3n**BigInt(cap);
  const basis=i=>Array.from({length:n},(_,j)=>i===j?1n:0n);
  // Switch between monic quotient presentations, using the smaller matrix.
  let A;
  if(n<=2*d){
   let g0=basis(0);
   function step(a){const z=a[n-1],r=[0n,...a.slice(0,-1)];return r.map((v,j)=>((v-z*G[j])%P+P)%P);}
   for(let i=0;i<d;i++){const u=step(g0),v=step(u);g0=g0.map((x,j)=>(x+u[j]+v[j])%P);}
   const columns=[];for(let j=0;j<n;j++){columns.push(g0);g0=step(g0);}
   A=Array.from({length:n},(_,i)=>columns.map(col=>col[i]));
  }else{
   let D=[1n];for(let i=0;i<d;i++){
    const z=Array(D.length+2).fill(0n);D.forEach((x,i)=>{for(let j=0;j<3;j++)z[i+j]+=x;});D=z;
   }
   const v=D.length-1,a=G.slice();for(let i=a.length-1;i>=v;i--){
    const x=a[i]%P;if(x)for(let j=0;j<v;j++)a[i-v+j]=(a[i-v+j]-x*D[j])%P;
   }
   let col=a.slice(0,v);while(col.length<v)col.push(0n);col=col.map(x=>(x%P+P)%P);
   const columns=[];for(let i=0;i<v;i++){
    columns.push(col);const z=col[v-1];col=[0n,...col.slice(0,-1)].map((x,j)=>((x-z*D[j])%P+P)%P);
   }
   A=Array.from({length:v},(_,i)=>columns.map(col=>col[i]));
  }
  const e=vals(A,3n,cap);
  for(let k=0;k<cap;k++){const got=e.reduce((z,a)=>z+Math.min(a,k),0);if(got!==predicted(d,s,k))throw Error([N,d,k,got,predicted(d,s,k),e]);comparisons++;}
  if(e.reduce((x,y)=>x+y,0)!==(2*s+1)*d)throw Error('order');
  boxes++;
 }
}
console.log({boxes,comparisons});
function T(p,s,d,k){
 if(s===0||k===0)return 0;
 const H=p**(s-1),g=H-1,e=(p-1)*H;
 if(d<=e)return d+T(p,s-1,d,k-1);
 if(e*k<=d+g)return (g+e)*k-Math.max(0,e*k+g-d);
 return d+T(p,s-1,d,k-1);
}
let tameBoxes=0,tameLayers=0;
for(const [p,s] of [[2,1],[2,2],[2,3],[2,4],[2,5],[2,6],[3,1],[3,2],[3,3],[5,1],[5,2],[5,3],[7,1],[7,2]]){
 const N=p**s,n=N-1,bin=[];let t=1n;
 for(let j=1;j<=N;j++){t=t*BigInt(N+1-j)/BigInt(j);bin.push(t);}
 const edge=(p-1)*p**(s-1);
 const sample=[...new Set([1,2,3,8,edge-1,edge,edge+1,edge+2,Math.min(N,65),Math.min(N+2,72)])].filter(d=>d>0&&d<=72);
 for(const d of sample){
  const cap=d+s+2,P=BigInt(p)**BigInt(cap),mod=x=>(x%P+P)%P;let A;
  if(d<n)A=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i>=j?mod(bin[i-j]):0n));
  else{
   function step(a){const z=a[n-1],r=[0n,...a.slice(0,-1)];return r.map((x,i)=>mod(x-z*bin[i]));}
   let col=Array(n).fill(0n);col[0]=1n;for(let j=0;j<d;j++)col=step(col);
   const cols=[];for(let j=0;j<n;j++){cols.push(col);col=step(col);}
   A=Array.from({length:n},(_,i)=>cols.map(x=>x[i]));
  }
  const e=vals(A,BigInt(p),cap);
  for(let k=1;k<cap;k++){
   if(T(p,s,d,k)!==e.reduce((a,x)=>a+Math.min(k,x),0))throw Error([p,s,d,k,e]);
   tameLayers++;
  }
  if(e.reduce((a,x)=>a+x,0)!==s*d)throw Error('total');
  tameBoxes++;
 }
}
console.log({tameBoxes,tameLayers});
```
