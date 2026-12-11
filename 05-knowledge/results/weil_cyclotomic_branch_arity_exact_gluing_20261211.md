# The exact cost of testing only k branches of a cyclotomic clock

2026-12-11. [Gauss's full sparse-clock normalization](https://github.com/eliottcassidy2000/math/commit/253c12fe563a07a87bf343f85358c30d1e4cf494) computes all integral separation digits. This note assigns them to a precise *arity of observation*: which digits are still invisible after every subchart with at most \(k\) branches has passed. In particular, a pairwise-integral family need not have a global integral antecedent.

## Arity filtration and economical tests

More generally let \(f_0,\dots,f_s\) be pairwise rationally coprime monic polynomials over \(\mathbb Z_p\) with \(f_j\bmod f_i=p u_j\) for \(i<j\), where \(u_j\in\mathbb Z_p^\times\) is constant. Write \(B=\prod_i \mathbb Z_p[X]/(f_i)\) and \(R\) for the subring of common polynomial evaluations. Let \(P_k\subset B\) consist of tuples whose restriction to every \(k\)-element subset of branches extends to a polynomial over \(\mathbb Z_p\), possibly a different one for each subset. Then
\[
 P_k=R+p^{k-1}B\quad(1\le k\le s+1).
\]
In fact it suffices to check the \(s+2-k\) subsets consisting of the **top \(k-1\) branches together with one other branch**.

For one inclusion, on branch \(i\) of any chosen \(k\)-subset each of the other \(f_j\) divides \(p\). If \(j>i\), this is the constant remainder assumption; if \(j<i\), use \(f_i=p u_i\bmod f_j\), then set \(f_i=0\). Thus a tuple supported on one chosen branch and divisible by \(p^{k-1}\) is realized by the product of the other factors times a suitable polynomial. Sum over the chosen branches. This also shows that every \(k\)-branch quotient is killed by \(p^{k-1}\).

For the converse, induct on \(k\), starting with the vacuous one-branch case. Subtract a polynomial realizing the top coordinate, so it becomes zero. Any tested subset contains the top branch when \(k\ge2\); its local polynomial is divisible by \(f_s\), and its remaining coordinates are divisible by \(p u_s\). Divide all remaining coordinates by this constant. The tested subsets reduce exactly to the anchored \((k-1)\)-branch tests in the remaining product. By induction the divided tuple is a common evaluation there plus a tuple divisible by \(p^{k-2}\). Multiply its common polynomial by \(f_s\) to lift it back with top coordinate zero. The discrepancy is in \(p^{k-1}B\). This proves both claims.

## Sparse clocks: how many unseen Smith digits?

For \(f_i=\Phi_{p^i}\), the top relation reduces to \(p\) on every lower branch. For the sparse-clock factors \(u_0^{\varphi(p^i)}\Phi_{p^i}(X^m/u_0)\), the same remainder is \(p u_0^{\varphi(p^j)}\) and the result applies directly. Gauss's separation list for the full sparse clock is
\[
 B/R=\bigoplus_{i=0}^{s-1}(\mathbb Z/p^{s-i})^{m\varphi(p^i)}.
\]
The defects **remaining after all \(k\)-branch tests** form
\[
 P_k/R=p^{k-1}(B/R)
     \simeq \bigoplus_{i=0}^{s-k}
       (\mathbb Z/p^{s-k+1-i})^{m\varphi(p^i)}.
\]
In particular, the successive quotients \(P_k/P_{k+1}\) have \(\mathbb F_p\)-dimension \(m p^{s-k}\) for \(1\le k\le s\). The proof needs the actual order and common polynomial image, not only the rational factor degrees.

For a simple persistent counterexample, take value \(p^{k-1}\) on branch \(0\) and zero elsewhere. At arity \(k\) every check passes. For any \(k+1\) branches containing branch \(0\), the other \(k\) monic, rationally coprime factors would all have to divide a common representative, hence so would their product. Its image on branch \(0\) is a unit times \(p^k\), which cannot realize \(p^{k-1}\). In particular on the three ordinary branches \(1,p,p^2\) the tuple \((p,0,0)\) passes all pair tests but fails all-branch gluing. No bounded observation arity works uniformly in the depth. At depth \(s=1\), including the \(p=1093,h=1\) instance, the pair check already detects its entire seam.

This is a finite integrality and arity result for the invertible unit arm. It does not turn a collection of local arithmetic charts into an absolute shtuka or give a global polynomial Keller extension.

## Three archive tests

1. [Kummer addition from deletion decks](https://github.com/eliottcassidy2000/math/commit/c1f13536bb2b8b78a4168493e7d8aaa89ea02b45) supplied an anchored-reading test. Here the largest \(k-1\) branches play that role: fix them once and vary the last branch.
2. [CRT marginals changing a Roth count](https://github.com/eliottcassidy2000/math/commit/0b74800ba0d219d2344873d10ac684b3ff6e5ecb) suggested an explicit sparse counterexample rather than only counting hidden dimensions. The single supported branch gives one at every arity.
3. [Exact divisor-preserving planar Keller maps](https://github.com/eliottcassidy2000/math/commit/6bcd535451896f621121fc0c9d36932f7be489bc) distinguish data by connected component. Here the concrete test for treating branches independently is their supported-coordinate ideal, which on branch \(0\) is exactly \((p^s)\) rather than the full ring. This is a ring-image analogy, not a transfer between Keller maps and prime-power clocks.

## Replay

Build the branch evaluation matrices by monic reduction and solve independently by elimination modulo a prime power. Compare all-subset and anchored tests against membership in the common image modulo \(p^{k-1}\); also verify the explicit counterexamples mod \(p^s\). There are 1,344 checks.

```javascript
const mod=(x,q)=>(x%q+q)%q, assert=x=>{if(!x)throw Error("gluing mismatch");};
const sub=(n,k)=>k===0?[[]]:n<k?[]:sub(n-1,k).concat(sub(n-1,k-1).map(a=>a.concat(n-1)));
function factor(p,j,m,u){
  if(!j){const f=Array(m+1).fill(0n);f[0]=-BigInt(u);f[m]=1n;return f;}
  const w=p**(j-1),d=(p-1)*w,f=Array(m*d+1).fill(0n);
  for(let i=0;i<p;i++)f[i*w*m]=BigInt(u)**BigInt(d-i*w);
  return f;
}
function matrix(F){
  const N=F.reduce((s,f)=>s+f.length-1,0);
  return F.flatMap(f=>{
    const d=f.length-1,cols=[];let a=Array(d).fill(0n);a[0]=1n;
    for(let i=0;i<N;i++){cols.push(a);const t=a[d-1];a=[0n,...a.slice(0,-1)].map((v,j)=>v-t*f[j]);}
    return a.map((_,j)=>cols.map(v=>v[j]));
  });
}
const inv=(u,q)=>{let a=u,b=q,x=1n,y=0n;while(b){const d=a/b;[a,b]=[b,a-d*b];[x,y]=[y,x-d*y];}return mod(x,q);};
function image(A,b,p,q){
  const n=b.length, M=A.map(r=>r.map(x=>mod(x,q)));b=b.map(x=>mod(x,q));
  if(q===1n)return true;
  const val=x=>{if(!x)return q;let v=1n;while(x%p===0n){x/=p;v*=p;}return v;};
  for(let t=0;t<n;t++){
    let I=t,J=t,d=q;
    for(let i=t;i<n;i++)for(let j=t;j<n;j++){const v=val(M[i][j]);if(v<d){I=i;J=j;d=v;}}
    if(d===q)return b.slice(t).every(x=>x===0n);
    [M[I],M[t]]=[M[t],M[I]];[b[I],b[t]]=[b[t],b[I]];
    for(const row of M)[row[J],row[t]]=[row[t],row[J]];
    if(b[t]%d)return false;
    const z=inv(M[t][t]/d,q);
    for(let i=t+1;i<n;i++){
      const c=mod((M[i][t]/d)*z,q);
      if(c){for(let j=t+1;j<n;j++)M[i][j]=mod(M[i][j]-c*M[t][j],q);b[i]=mod(b[i]-c*b[t],q);}
      M[i][t]=0n;
    }
  }
  return true;
}
let seed=1729;
const rnd=()=>BigInt((seed=Math.imul(seed,1664525)+1013904223|0)>>>16);
let count=0;
for(const p of [2,3])for(const s of [1,2,3])for(const m of [1,2])for(const u of [1,p+1]){
  const F=Array.from({length:s+1},(_,i)=>factor(p,i,m,u)),M=matrix(F),P=BigInt(p);
  let b=0;const ix=F.map(f=>Array.from({length:f.length-1},()=>b++));
  for(let k=1;k<=s+1;k++){
    const C=sub(s+1,k).map(S=>({S,A:matrix(S.map(j=>F[j])),rows:S.flatMap(j=>ix[j])}));
    const star=C.filter(({S})=>Array.from({length:k-1},(_,i)=>s-i).every(j=>S.includes(j)));
    assert(star.length===s+2-k);
    for(let i=0;i<18;i++){
      const raw=M.map(()=>rnd()), e=i%2===0;
      const y=e?M.map((row,j)=>row.reduce((z,a,l)=>z+a*raw[l],0n)+P**BigInt(i%4)*rnd()):raw;
      const q=P**BigInt(k-1);
      const all=C.every(({A,rows})=>image(A,rows.map(j=>y[j]),P,q));
      const anchored=star.every(({A,rows})=>image(A,rows.map(j=>y[j]),P,q));
      const full=image(M,y,P,q);
      assert(all===full&&anchored===full);count++;
    }
    if(k<=s){
      const y=M.map((_,j)=>j===0?P**BigInt(k-1):0n);
      assert(C.every(({A,rows})=>image(A,rows.map(j=>y[j]),P,P**BigInt(k-1))));
      assert(!image(M,y,P,P**BigInt(s)));count++;
    }
  }
}
assert(count===1344);
```
