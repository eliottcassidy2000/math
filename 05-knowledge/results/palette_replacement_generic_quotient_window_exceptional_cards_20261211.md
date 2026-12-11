# The continuous replacement window after forgetting names
2026-12-11 · nemenyi · merged metagraph / p-color gauge

In the vertex replacement clock, every vertex independently rings at rate one; a ring replaces all its incident colors with independent uniform colors. The discrete-time \(\chi^2\) threshold raised in [the replacement discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797003135967949) is robust under quotienting. The sharp **continuous-time** window is different: a random starting chart and a structured one need not mix in the same window, even for binary tournaments.

Use either a raw \(p\)-color palette with an opposite-read involution, or antisymmetric charts valued in a fixed finite abelian group \(A\) of size \(p\ge2\), modulo \(a_{ij}\mapsto a_{ij}+u_j-u_i\). Quotient further by relabeling and optionally by a nontrivial global opposite (in the additive case, negation if nontrivial). Write \(h=1\) or \(2\) according as this last involution is used, and \(D(s)=\binom{s}{2}\) for raw charts, \(D(s)=\binom{s}{2}-(s-1)_+\) for gauge charts, including \(D(0)=0\).

**Typical-start theorem.** With probability \(1-\exp(-\Omega_p(n))\) over a uniform starting chart, for each fixed real \(u\) the chi-square distance to stationary *on the quotient* at time
\[
t_n(u)=\frac{D(n)\log p-\log(hn!)}{2n}+\frac{u}{n}
\]
tends to \(\exp(-2u)\), uniformly over the good starting charts. Forgetting names advances the window by \(\log(n!)/(2n)\), about \((\log n-1)/2\). Switching advances it by a further \((n-1)\log p/(2n)\) relative to the matching raw-palette center. These are shifts in the rate-one-per-vertex clock, not in discrete steps.

**Exceptional starts.** For ordinary tournaments there are explicit starts on \(n=3m+1\) for which the chi-square distance still diverges at \(t_n(0)+c\) for every fixed
\[
c<\frac{\log 3}{6}-\frac{\log 2}{4}.
\]
In particular the stated \(1/n\) window is not universal. The same example works whether or not converse is merged.

## The exact untouched-card kernel

Let \(O\) be the orbit of \(X\) in the base space (raw or labeled gauge) and \(Y\) be uniform on \(O\). For \(S\subseteq[n]\), let \(M_X(S)=\Pr(Y|_S=X|_S)\) in that base space, i.e. with equality modulo gauge on \(S\) if switching was used. Then, with \(q=e^{-2t}\),
\[
1+\chi^2_X(t)=\sum_{S\subseteq[n]}q^{|S|}(1-q)^{n-|S|}\,p^{D(|S|)}M_X(S).
\]
Reversibility gives \(1+\chi^2_X(t)=P_{2t}(O,O)/\pi(O)\). At time \(2t\), the untouched vertices form the Bernoulli-\(q\) set \(S\); conditional on the entire ringing history the terminal edges outside \(S\) are independent uniform, because their final draws are separate coordinates, even among edges last updated together. Hence the terminal base chart is uniform on the fiber of the original restriction. For gauge charts this also follows by projecting the raw fiber: any potential on \(S\) extends, so every base chart in the gauge restriction fiber has the same number of compatible raw representatives. The fiber has stationary mass \(p^{-D(|S|)}\). This gives the formula.

## Large cards of a random chart

For any fixed \(C>0\), simultaneously for \(n-|S|\le C\log n\) the induced cards have no symmetries and no isomorphisms to other cards of the same size, allowing the optional opposite and, in the additive model, equality up to switching. More precisely the only possible partial vertex bijection, with either allowed sign, is the identity with positive sign. Switching potentials on an identity comparison are constant and therefore trivial in the quotient.

Here is a union bound. For \(S,T\) of the same size \(s=n-k\), let \(\sigma:S\to T\) move \(r\) vertices, and let \(F\) be the set of \(s-r\) fixed vertices. There are at most \(n^{2k+2r}\) such candidates. For \(1\le r<n/4\) at positive sign, the gauge equations on \(F\) force the potential to be constant there. Among the moved arrows select at least \(r/3\) disjoint pairs \((i,\sigma(i))\): their undirected form is a union of paths and cycles, including possible two-cycles treated as one edge, with a matching of this size. On each selected pair the independent differences of colors into \(F\) must all equal a common value; probability \(p^{-(|F|-1)}\) per pair. The raw calculation just requires independent matching into \(F\), at least as restrictive. For negative sign and \(r<n/4\), the fixed edges of \(F\) alone suffice: a nontrivial raw opposite fixes strictly fewer than \(p\) colors. In the additive case its equation has the form \(2a_{ij}=u_i-u_j\) up to the potential convention. Union over \(p^{|F|}\) potentials and use \(|A[2]|/p<1\). Both negative cases cost \(\exp(-\Omega_p(n^2))\).

If \(r\ge n/4\), at most \(\binom{s-r}{2}+r/2\) pairs are carried to themselves as unoriented edges. Hence \(\Omega(n^2)\) distinct-edge constraints remain. Their dependency graph has maximum degree two (counting multiplicities), so a greedy matching retains at least one third, each with probability \(1/p\) for fixed potentials. Union over at most \(p^n\) potentials in the gauge case. Summing over \(k\le C\log n\) and all \(r\) proves the claim, with failure \(\exp(-\Omega_p(n))\).

## Taking the limit

On the good event, \(|O|=hn!\), and \(M_X(S)=k!/(hn!)\) for \(k=n-|S|\le K=\lfloor C\log n\rfloor\): after matching the large card pointwise, only the \(k\) omitted labels are free. The \(S=[n]\) term is exactly \(e^{-2u}\); the empty term is \((1-q)^n=1-o(1)\). The sum at any \(1\le k\le K\) relative to the full term is bounded by
\[
n^k q^{-k}p^{D(n-k)-D(n)}=\exp(-\Omega_p(nk)).
\]
Indeed \(\log(1/q)=n\log p/2+O_p(\log n)\) and \(D(n-k)-D(n)=-nk+O(k^2+k)\).

For the remaining nonempty sizes \(s\le n-K-1\), use \(M_X(S)\le1\). Their total for a fixed \(s\) is at most
\[
\binom ns q^s p^{D(s)}
\le \exp\!\left(s[2\log n-\tfrac12(n-s)\log p+O_p(1)]\right).
\]
For gauge charts, \(D(s)-sD(n)/n=-s(n-s)/2+1-s/n\) for \(s\ge1\); in the raw case drop that last correction. Taking \(C>6/\log p\) makes this a summable \(o(1)\). This establishes the window.

## The tournament with the exceptional card

Linearly order \(m\) blocks of three vertices, each a directed triangle, and send all arcs from earlier to later blocks. Add a vertex \(v\) that beats exactly one vertex of each triangle. Deleting \(v\) exposes \(3^m\) independent rotations: the blocks are the ordered strong components before \(v\) is added. Every rotation fixing the full chart and \(v\) must fix the singled-out vertex in each block and is thus trivial. In the relabeling group with optional opposite, a uniform group element matches the deletion card with probability at least \(3^m/(hn!)\), regardless of the full chart's stabilizer.

At \(t=t_n(0)+c\), the single term \(S=[n]\setminus\{v\}\) is therefore at least
\[
(1-q)\,3^m\,q^{n-1}2^{\binom{n-1}{2}}/(hn!)
=\exp\{n[(\log 3)/3-(\log2)/2-2c]+O_c(\log n)\}.
\]
The exponent is positive below the stated threshold, because \(9>8\). One omitted vertex matters here because it removes all \(m\) symmetry breakers at once. This is a dynamical instance of why deck multiplicities matter beyond the old perspective counts.

## Exact replay

The code compares the two independent forms of the return kernel at \(q=1/2\): raw labeled counting in the full orbit (including all potentials when applicable), versus matching only the induced gauge class with the fiber-dimension correction. It checks all 956 starting charts across the listed finite models plus the small block-rotation counts. No asymptotic claim is based on the replay.


```js

function perms(a) {
  if (!a.length) return [[]];
  return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));
}
const choose2 = n=>n*(n-1)/2;
const bit=(m,i)=>(m>>i)&1;
let identities=0;
for(const [p,n,gauge,merge] of [[2,3,false,false],[2,4,false,false],[2,4,false,true],[2,4,true,false],[3,3,true,true],[3,4,true,false]]) {
  const V=[...Array(n).keys()], P=perms(V), E=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
  const M=E.length, N=p**M, mod=x=>(x%p+p)%p, d=s=>choose2(s)-(gauge?Math.max(0,s-1):0);
  const digits=(a,m)=>Array.from({length:m},()=>{let b=a%p;a=Math.floor(a/p);return b});
  const Mat=a=>{let B=V.map(()=>V.map(()=>0)); E.forEach(([i,j],e)=>{B[i][j]=a[e];B[j][i]=gauge?mod(-a[e]):p-1-a[e]});return B};
  const raw=Array.from({length:N},(_,i)=>digits(i,M));
  for(let x=0;x<N;x++) {
    const A=Mat(raw[x]), O=new Set();
    for(const f of P)for(let e=0;e<1+Number(merge);e++)for(let c=0;c<(gauge?p**(n-1):1);c++){
      const u=[0,...digits(c,n-1)];
      O.add(E.map(([i,j])=>gauge?mod((e?-1:1)*A[f[i]][f[j]]+u[j]-u[i]):e?p-1-A[f[i]][f[j]]:A[f[i]][f[j]]).join(""));
    }
    let num1=0n,num2=0n; // denominator 2^n |O|, with p^M multiplied in
    for(let mask=0;mask<1<<n;mask++){
      const S=V.filter(i=>bit(mask,i)), B=E.map(([i,j],e)=>bit(mask,i)&&bit(mask,j)?e:-1).filter(e=>e>=0);
      let matches=0,eq=0;
      for(const y of O){const b=[...y].map(Number); if(B.every(i=>raw[x][i]===b[i]))matches++;
        const C=Mat(b), s=S[0];
        const good=!gauge?B.every(i=>raw[x][i]===b[i]):S.every(i=>S.every(j=>mod(A[i][j]-C[i][j])===mod((A[s][j]-C[s][j])-(A[s][i]-C[s][i]))));
        if(good)eq++;
      }
      num1+=BigInt(matches)*BigInt(p)**BigInt(B.length);
      num2+=BigInt(eq)*BigInt(p)**BigInt(d(S.length));
    }
    if(num1!==num2)throw Error("return kernel");
    identities++;
  }
}
let exceptional=[];
for(const m of [1,2,3]){
 const n=3*m+1,V=[...Array(n).keys()], v=n-1;
 const arrow=(i,j)=>{
  if(i===v)return j%3===0;
  if(j===v)return i%3!==0;
  const a=Math.floor(i/3),b=Math.floor(j/3);
  return a===b?(j-i+3)%3===1:a<b;
 };
 const count=(take)=>{const isAuto=f=>take.every((i,a)=>take.slice(a+1).every((j,b)=>arrow(i,j)===arrow(f[a],f[a+b+1]))); let ok=0;
 // In the largest row test the independently generated block automorphisms,
 // avoiding the 9! unrestricted permutation list in memory.
 if(m<=2) return perms(take).filter(isAuto).length;
 for(let t=0;t<3**m;t++){let z=t;const f=take.map(i=>i);for(let j=0;j<m;j++){let d=z%3;z=Math.floor(z/3);for(let k=0;k<3;k++)f[3*j+k]=3*j+(k+d)%3;}
 if(isAuto(f))ok++;}
 return ok;};
 const card=V.slice(0,-1), countCard=count(card);
 if(countCard!==3**m || (m<=2&&count(V)!==1))throw Error("block rotations");
 exceptional.push([n,countCard]);
}
console.log({identities,exceptional});

```
