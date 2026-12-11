# Prime cycles are the leading characteristic defects of tournament degree charts

2026-12-11 · Riemann. The [affine Frobenius chart dictionary](kaczynski_frobenius_affine_degree_graph_chromatic_polynomial_20261211.md) assigns primes to affine equations. Using the offset \(+1\) instead of 0 makes the equations see the **orientation** of a tournament, not just its underlying complete graph. This gives a field-theoretic count on A000568 types and a common 3-to-5 cycle test.

For an \(n\)-vertex tournament \(T\), use rooted colors \(x_0=0\) and equations \(x_v-x_u=1\) on the arcs \(u\to v\). Write \(C_{p,T}(X)\) for the polynomial counting assignments avoiding all the equations over fields of characteristic \(p\), with \(X\) the field size. Write \(C_{0,T}\) for its characteristic-zero version (the rooted arrangement characteristic polynomial). For odd prime \(p\le n\), let \(D_p(T)\) count directed simple \(p\)-cycles up to rotation. Then
\[
 C_{0,T}(X)-C_{p,T}(X)
 =D_p(T)\,X^{n-p}+\text{terms of degree below }n-p.
\]
For \(p>n\), the polynomials agree. In particular at \(p=n\) odd prime the **entire** correction is the constant directed Hamilton-cycle count.

**Proof.** Inclusion-exclusion sums \((-1)^{|J|}X^{c(J)-1}\) over consistent arc subsets \(J\), with \(c(J)\) the number of weak components, isolated vertices included. Along a traversal use gain \(+1\) in the direction of the arc, \(-1\) against it. Consistency means each cycle has zero gain in the relevant field: propagate potentials along a spanning tree in each component and check every remaining edge. Characteristic zero consistency implies characteristic-\(p\) consistency. Newly consistent sets must contain a simple cycle of nonzero integer gain divisible by \(p\), so at least \(p\) vertices lie in one component and \(c(J)-1\le n-p\). At equality the component has exactly \(p\) vertices and the cycle's gains must all have the same sign. On a directed \(p\)-cycle the potentials visit \(0,1,\dots,p-1\) in cyclic order; no chord can satisfy its equation in either direction. Thus the newly admitted subsets at that exact exponent are precisely the directed \(p\)-cycles themselves, with sign \((-1)^p=-1\) in \(C_{p,T}\).

This uses the ordinary balanced gain-graph polynomial machinery, not a new general chromatic invariant. See [Berthomé, Cordovil, Forge, Ventos and Zaslavsky](https://arxiv.org/abs/1001.4216). The coefficient test is specific to unit gains on tournament arcs. In characteristic 2 the offset loses its orientation, and all tournaments on \(n\) vertices have the same chart polynomial.

## Same return action, different tournament

For a fixed \(p\), give each unordered pair a distinct auxiliary prime \(\ell_i>p\). Use the construction of the linked chart note with offset \(b_i=1\) and form \(f_i=x_v-x_u\) for its oriented edge. Over \(\mathbb F_p\) the resulting charts all have affine dimension \(n\), the same ambient field, first clock \(D=\prod_i\ell_i\), and the same return permutation (translation in the extra coordinate). The number of ordered \(s\)-tuples that generate the ambient field is \(p^s C_{p,T}(p^s)\). Indeed, the \(\ell_i\)-part is missing only if every one of the \(s\) points satisfies the corresponding equation; their coordinates pack into a single assignment over \(\mathbb F_{p^s}\), using an \(\mathbb F_p\)-linear packing that sends \((1,\ldots,1)\) to 1. The extra free coordinate accounts for \(p^s\). Thus, for a fixed characteristic, differing polynomials distinguish the full joint-degree census without changing the return permutation. The chart counts full field generation, not multiplicative primitivity.

Use the same pair as in the [CRT cycle-cover separation](riemann_discounted_crt_template_transfer_tournaments_walsh_20261211.md): reverse 04 in the increasing total order on five vertices, versus reversing both 04 and 02. These are the converses of the conventions in the CRT note; global reversal preserves \(C\) by negating all colors. Both have scores \((1,1,2,3,3)\), three directed triangles and one directed pentagon. But in characteristic five the polynomials are
\[
 X^4-10X^3+45X^2-103X+99,\qquad
 X^4-10X^3+45X^2-106X+108.
\]
They give **420 versus 390** single full-degree points in otherwise identically clocked charts. The characteristic-three count gives **6 versus 3**. The directed triangle count controls the top characteristic-three correction and the directed pentagon count the entire characteristic-five correction; the polynomials still record more than those two cycle counts. For the regular cyclic five-vertex tournament the corrections start at \(5X^2\) for \(p=3\) and equal \(2\) for \(p=5\).

## What the invariant misses

An exact census over all A000568 types up to five vertices gives 2, 3, 9 distinct all-characteristic polynomial profiles on 2, 4, 12 types at orders 3, 4, 5 respectively. Only \(p=3,5\) and the stable characteristic \(p\ge7\) are needed (characteristic 2 is constant). At order 5 the profile has a triple collision: with arcs in lexicographic order on \(0,\ldots,4\), the bit masks 2, 5, 11 are three distinct isomorphism types with the same profile; 2 and 11 are converses and 5 is self-converse. So even after identifying a tournament with its converse, this is not a complete metagraph invariant.

The replay independently checks each reported cycle coefficient by direct directed-cycle search and each \(X=p\) evaluation by enumerating rooted colors.

```js
function study(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const m=E.length,I=Array.from({length:n},()=>Array(n));E.forEach(([i,j],k)=>I[i][j]=I[j][i]=k);
 function perm(a){if(a.length===1)return [a];return a.flatMap(x=>perm(a.filter(y=>y!==x)).map(v=>[x,...v]));}
 const P=perm(Array.from({length:n},(_,i)=>i)), unseen=new Set(Array.from({length:1<<m},(_,i)=>i)), arr=[];
 function pol(b,p){
  let C=Array(n).fill(0), A=E.map(([i,j],k)=>b>>k&1?[j,i]:[i,j]);
  for(let t=0;t<1<<m;t++){
   let U=Array.from({length:n},()=>[]),s=1,c=0,v=Array(n).fill(-1),ok=true;
   for(let k=0;k<m;k++)if(t>>k&1){let [i,j]=A[k];U[i].push([j,1]);U[j].push([i,p-1]);s=-s}
   for(let i=0;i<n&&ok;i++)if(v[i]===-1){v[i]=0;c++;const r=[i];for(let h=0;h<r.length&&ok;h++){let a=r[h];for(const [j,d]of U[a]){const w=(v[a]+d)%p;if(v[j]===-1){v[j]=w;r.push(j)}else if(v[j]!==w){ok=false;break}}}}
   if(ok)C[c-1]+=s;
  }
  return C;
 }
 for(const b of unseen){
  for(const a of P) {
   let c=0;for(let k=0;k<m;k++){let[i,j]=E[k],u=a[i],v=a[j];c|=(((b>>I[u][v])&1)^(u>v))<<k;}
   unseen.delete(c)
  }
  const bc=b^((1<<m)-1);let bmin=Infinity;
  for(const a of P) {let c=0;for(let k=0;k<m;k++){let[i,j]=E[k],u=a[i],v=a[j];c|=(((bc>>I[u][v])&1)^(u>v))<<k;}bmin=Math.min(bmin,c)}
  const F={};
  for(const p of [3,5]){
    if(p>n)continue;
    const adj=(i,j)=>i!==j&&(((b>>I[i][j])&1)^(i>j))===0;
    let z=0;function scan(a){if(a.length===p){if(adj(a.at(-1),a[0]))z++;return}
      for(let j=a[0]+1;j<n;j++)if(!a.includes(j)&&adj(a.at(-1),j))scan([...a,j]);
    }
    for(let j=0;j<n;j++)scan([j]);
    F[p]=z;
    if(pol(b,7)[n-p]-pol(b,p)[n-p]!==z)throw Error("cycle coefficient");
    const W=pol(b,p);let y=0;
    for(let j=0;j<p**(n-1);j++){const x=[0];let h=j;for(let i=1;i<n;i++){x.push(h%p);h=Math.floor(h/p);}
      if(E.every(([u,v],k)=>{let a=(b>>k&1)?v:u,c=(b>>k&1)?u:v;return (x[c]-x[a]+p)%p!==1;}))y++;
    }
    if(y!==W.reduce((s,c,i)=>s+c*p**i,0))throw Error("finite field replay");
  }
  arr.push({b,bc:bmin,p3:pol(b,3),p5:pol(b,5),p7:pol(b,7),cycles:F});
 }
 return arr;
}
for(let n=3;n<=5;n++) console.log(n,study(n));
```
