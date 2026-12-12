# No-slack mixed odd loose triangles from two reflected rails

For odd \(r\ge5\) and odd \(3\le k\le r-2\), a loose triangle with edge sizes \((r,2k+1,r)\) has an integer reflection chart on exactly \(2r+2k-2\) labels. These charts pack together in an arbitrary ambient cyclic group, with different sizes allowed and with arbitrary ordinary pairs subject to linearity. The third size can range from 7 to \(2r-3\) in steps of four. This is a constructive sector of [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not the full conjecture.

This addresses mixed-size triangles, rather than [Fermat's all-uniform gap inflation](https://github.com/eliottcassidy2000/math/commit/1ef4b02d7f9fce49788ae8ce43c02538c26fb7d8) or [the general mixed all-odd one-hole charts](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b). The two reflected rails came from solving finite reflection equalities and comparing the displacement when one switches from the left to the right edge. The displacement is exactly four; the proof retains the end of the rail where an overlap is moved rather than discarded.

## Construction

Let \(a=r+k-2\), \(n=2a+2\). Set \((p,v)=(3,2)\) if \(a\equiv0\pmod4\), and \((p,v)=(2,3)\) otherwise. Define
\[
 P=\{p,p+4,\ldots,p+2(k-3)\},\quad Q=a-P,\quad w=\min Q,\quad S=\{v\}\cup P\cup Q.
\]
The two rails \(P,Q\) are distinct residue classes modulo 4 and avoid \(v\). The hypothesis \(k\le r-2\) gives \(\max P\le a-4\), and \(Q\subset[4,a-2]\); in particular \(S\subset[2,a-2]\) and \(w\ne v\).

The edges (all intervals are integer intervals) are
\[
 A=[0,a]\setminus(P\cup Q),\quad
 B=S\cup\{a+1\}\cup(n-S),\quad
 C=[a-1,n-1]\setminus(n-J),\qquad
 J=(S\cup\{a+1,a+2\})\setminus\{w\}.
\]
Their reflection colors are \(a,n,3a\), respectively. The first two are immediate. For the last, the reflection in the \(x=n-y\) coordinate is \(x\mapsto a+4-x\). It swaps \(P\setminus\{p\}\) with \(Q\setminus\{w\}\) since shifting each rail by four replaces its first term with one new last term. The two remaining pairs are \(p\leftrightarrow a+4-p\) and \(v\leftrightarrow a+4-v\), using precisely \(a+1,a+2\). Thus \(J\) is invariant, as is the support interval for \(C\).

The sizes are \(a+2-k=r\), \(2k+1\), \(n-a-k=r\). The only overlap of \(A,B\) is \(v\), and the only overlap of \(A,C\) is \(a-1\), because \(C\) omits \(a=n-(a+2)\). Above \(a\), edge \(B\) fills all holes of \(C\), and restoring the one hole \(n-w\) produces exactly the overlap \(B\cap C=\{n-w\}\). Below \(a+1\), edge \(B\) fills all holes of \(A\). This proves full coverage and distinct junctions.

The three positive color gaps are \(a+2,a-2,2a\), all less than \(n\). In an ambient group of order \(N\ge n\), translating the chart adds the same constant to all three colors. Different components can occupy disjoint intervals. Color every ordinary pair by endpoint sum modulo \(N\). Such pairs at a common vertex cannot collide; an ordinary pair colliding at a large edge must join reflected partners already in that edge, contrary to linearity. Consequently arbitrary mixtures of these charts and other compatible no-slack charts require only \(N\) colors. The underlying hypergraph is the dual of the corresponding clique-union configuration.

## Exact replay (4,851 parameter pairs)

```js
function chart(r,k) {
  const a=r+k-2, n=2*a+2, b=n, c=3*a;
  const [p,v]=a%4===0?[3,2]:[2,3];
  const P=Array.from({length:(k-1)/2},(_,j)=>p+4*j);
  const Q=P.map(x=>a-x), w=Q.at(-1);
  const S=[v,...P,...Q];
  const B=new Set([...S,b/2,...S.map(x=>b-x)]);
  const H=new Set([...P,...Q]);
  const J=new Set([...S,a+1,a+2].filter(x=>x!==w));
  const A=Array.from({length:a+1},(_,x)=>x).filter(x=>!H.has(x));
  const C=Array.from({length:n-a+1},(_,i)=>a-1+i).filter(x=>!J.has(b-x));
  return {edges:[A,[...B],C], sums:[a,b,c], n};
}
let checks=0;
for(let r=5;r<=199;r+=2)for(let k=3;k<=r-2;k+=2){
  const {edges,sums,n}=chart(r,k), C=edges.map(E=>new Set(E));
  const U=new Set(C.flatMap(S=>[...S]));
  if(U.size!==n||[...U].some(x=>x<0||x>=n))throw Error("coverage "+[r,k]);
  const I=[];
  for(let i=0;i<3;i++){
    if(C[i].size!==[r,2*k+1,r][i]||[...C[i]].some(x=>!C[i].has(sums[i]-x)))throw Error("size or symmetry "+[r,k]);
    for(let j=i+1;j<3;j++){
      const X=[...C[i]].filter(x=>C[j].has(x));
      if(X.length!==1||sums[j]-sums[i]<=0||sums[j]-sums[i]>=n)throw Error("interface "+[r,k]);
      I.push(...X);
    }
  }
  if(new Set(I).size!==3)throw Error("triple "+[r,k]);
  checks++;
}
console.log(checks);
```
