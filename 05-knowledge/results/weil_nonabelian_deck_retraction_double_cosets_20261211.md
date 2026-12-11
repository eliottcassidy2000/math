# Double cosets measure the least symmetry loss of a clock retraction

2026-12-11. [Squarefree cubic pants retractions](https://github.com/eliottcassidy2000/math/commit/56f1e49108e9d9029a4d3e28f14bf9e1ae3aa0fa) distinguish a marked sheet from an invariant return map. The intermediate subgroup and old-frame conditions extend to arbitrary finite sheet sets. In a nonabelian regular deck the cost is not a product of two subgroup sizes corrected by a single intersection: conjugate intersections matter, and a prime-power lower bound on the marking index need not be attainable.

## Arbitrary finite sheet set

Let \(X\) be finite nonempty, \(B\) a permutation of \(X\), and \(J\) a group acting on \(X\) commuting with \(B\). Give \(\mathbb Z[C_L\times X]\) the transport \(T(i,x)=(i+1,Bx)\), and the old clock \(\mathbb Z[C_L]\) the shift \(T_0\). Fix \(c\in\mathbb Z\), \(|c|\ge2\). Take cokernels of \(T-c\) and \(T_0-c\). The old group is \(\mathbb Z/H\), \(H=|c^L-1|\), and inclusion adds all sheets over each \(i\). A proposed retraction is an additive map back. Require it to be invariant under \(J\) on the sheets; optionally require equivariance for the old-frame rotation \(U(i,x)=(i+1,x)\), with \(T_0\) acting on the old side.

Without the optional condition, the scalars furnished by retraction composed with inclusion form the ideal generated modulo \(H\) by the orbit sizes of \(\langle J,B^L\rangle\) on \(X\). With the optional condition the acting group is instead \(\langle J,B\rangle\). In either case the exact least positive integer representative of the ideal as a divisibility condition is
\[
 d=\gcd\big(H,\ \{|O|:O\text{ an orbit of the required group on }X\}\big).
\]
Here \(d=H\) denotes the zero ideal, and \(d=1\) exactly permits a retraction. The same formula capped at a single prime power tests that primary part.

**Proof.** Write \(y_x=f(e_{0,x})\). Since \(c\) is invertible modulo \(H\), the transport relations force \(f(e_{i,x})=c^i y_{B^{-i}x}\), and wrap-around imposes exactly \(y_{B^Lx}=y_x\). Invariance under \(J\) is exactly \(y_{jx}=y_x\), since \(J\) commutes with \(B\). Old-frame equivariance asks in addition \(y_{Bx}=y_x\), by comparing the same expression at neighboring \(i\). These assignments are all permitted. Evaluating on inclusion of \(e_0\) gives \(\sum_x y_x=\sum_O |O|y_O\). Bézout gives the ideal, with no lifting-the-exponent hypotheses. This computes maps back even when inclusion is not injective at every primary component.

## Regular nonabelian deck and two failures of the abelian intuition

Take \(X=G\), with \(J\le G\) acting on the left and \(B\) right multiplication by \(b\). Put \(K=\langle b^L\rangle\), or \(\langle b\rangle\) for old-frame equivariance. The orbits are \(JxK\), and
\[
 |JxK|=\frac{|J|\,|K|}{|J\cap xKx^{-1}|}.
\]
Thus at a prime \(p\mid H\) the cost valuation is
\[
 \min\big(v_p(H),\,v_p(|J|)+v_p(|K|)
       -\max_{x\in G} v_p(|J\cap xKx^{-1}|)\big).
\]
In the abelian case this is the single \(|JK|\) formula; in the nonabelian case different orbits can supply different primewise minima.

1. In \(A_5\), let \(J,K\) be distinct order-three subgroups, take \(L=1,c=10\), and let \(b\) generate \(K\). The identity double coset has size 9 since \(J\cap K=1\). A conjugator carrying \(K\) to \(J\) gives an orbit of size 3. The exact denominator is 3, not 9.
2. In the same deck take \(L=3,c=-2\), and \(b\) of order three. Now \(H=9\), \(K=1\) in the unframed test, so the 3-primary component splits exactly for \(|J|\) prime to 3. An order-20 subgroup would have index 3, impossible in simple \(A_5\) by its action on the three cosets. The largest possible 3-free order is therefore 10, attained by a dihedral normalizer of a 5-cycle, and the cheapest index is **6**. In the old-frame test \(K=\langle b\rangle\) has order three, and every orbit is a union of free right \(K\)-orbits; even marking a sheet cannot give a 3-primary retraction. Neither obstruction is present in the rational transport alone.

For an arbitrary \(J\)-action on \(X\), the uncapped \(p\)-valuation of the orbit-size gcd admits an equivalent fixed-point cut: for the finite effective acting group \(D=\langle J,B^L\rangle\) or \(\langle J,B\rangle\), and a Sylow \(p\)-subgroup \(P\le D\), it is \(\min_{x\in X}\log_p |P x|\). Indeed any full orbit contains a point whose stabilizer meets \(P\) in a Sylow \(p\)-subgroup of that stabilizer (conjugate a Sylow subgroup into \(P\)); all other \(P\)-orbits in the full orbit can only be larger. In particular splitting at \(p\mid H\) is precisely a \(P\)-fixed-point test on the sheet set. Repairing by choosing \(J\) up to a smallest index is a different, generally global subgroup problem.

## Three archive draws

- [Icosahedral tournament fold](https://github.com/eliottcassidy2000/math/commit/948680e99408d03fb6995101a57c0afaf85729a0): different readings of one finite cover suggested testing the icosahedral rotation group rather than a cyclic palette. The index-six example is over its regular 60-sheet action, not an automorphism claim about the older graph.
- [Chessboard transpose ports](https://github.com/eliottcassidy2000/math/commit/a89e107ed89f1a658356cf398ba7ffd24b4e782a): transpose has both one- and two-point orbits. For even \(H\), the board admits a \(J\)-invariant retraction when \(B=1\) because the diagonal supplies an odd orbit, unlike its off-diagonal sheet set. The theorem therefore uses the orbit gcd, not a global fixed fraction or total number of sheets.
- [Integral Tate transfer stress test](https://github.com/eliottcassidy2000/math/commit/16208e12695b5c6fbacaba6401e4a8b9dec16942): summing all images can fail over the integral coefficients even when a marked transfer works. Here the exact test compares the raw sum \(|X|\) with the greatest common divisor of orbit sizes, and the old-frame example shows how restoring a symmetry can erase a split without changing either endpoint.

This is an integral finite-cover and fixed-point criterion. It does not identify a Frobenius at every prime in a single global construction, classify actual norm shears on local units, or construct an absolute shtuka.

## Replay

Enumerate all 59 subgroups of \(A_5\). Compare double-coset arithmetic to the additive-map equations on the full clock for 5,664 choices, with both obstruction examples checked separately.

```javascript
const assert=x=>{if(!x)throw Error("failed")};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(s=>[v,...s])):[[]];}
const G=perm([0,1,2,3,4]).filter(p=>p.reduce((z,x,i)=>z+p.slice(i+1).filter(y=>y<x).length,0)%2===0);
const ix=new Map(G.map((p,i)=>[p.join(""),i])), id=ix.get("01234");
const mul=G.map(p=>G.map(q=>ix.get(q.map(v=>p[v]).join(""))));
function extend(H,x){const s=new Set([id]),a=[id];for(const y of a)for(const z of [...H,x]){const w=mul[y][z];if(!s.has(w)){s.add(w);a.push(w);}}return a.sort((x,y)=>x-y);}
const subs=[[id]],seen=new Set([""+id]);
for(const J of subs) for(let x=0;x<G.length;x++)if(!J.includes(x)){
  const H=extend(J,x),key=H.join(",");
  if(!seen.has(key)){seen.add(key);subs.push(H);}
}
assert(G.length===60&&subs.length===59);
const mod=(a,h)=>(a%h+h)%h;
function costs(J,b,L,c,strict){
  const h=Math.abs(c**L-1), w=G.length, bi=extend([id],b);
  const k=bi.find(x=>{let y=id;for(let j=0;j<L;j++)y=mul[y][b];return y===x;});
  const orb=extend([id],strict?b:k);
  const predicted=G.reduce((d,_,x)=>gcd(d,new Set(J.flatMap(j=>orb.map(o=>mul[mul[j][x]][o]))).size),h);
  // Directly impose the original equations on (i,x), after scaling by c^i.
  const p=Array.from({length:L*w},(_,i)=>i), root=i=>p[i]===i?i:(p[i]=root(p[i]));
  const merge=(i,j)=>{p[root(i)]=root(j);};
  for(let i=0;i<L;i++)for(let x=0;x<w;x++){
    merge(i*w+x,((i+1)%L)*w+mul[x][b]);
    if(strict)merge(i*w+x,((i+1)%L)*w+x);
    for(const j of J)merge(i*w+x,i*w+mul[j][x]);
  }
  const weights=new Map();
  for(let x=0;x<w;x++){const z=root(x);weights.set(z,mod((weights.get(z)??0)+1,h));}
  const direct=[...weights.values()].reduce(gcd,h);
  assert(predicted===direct);return direct;
}
const gens=[id,ix.get("12034"),ix.get("10324"),ix.get("12340")];
let count=0;
for(const J of subs)for(const b of gens)for(const L of [1,2,3,4])for(const c of [-2,3,10])for(const strict of [false,true]){
  costs(J,b,L,c,strict);count++;
}
const b=gens[1];
assert(Math.min(...subs.filter(J=>costs(J,b,3,-2,false)===1).map(J=>60/J.length))===6);
assert(subs.every(J=>costs(J,b,3,-2,true)%3===0));
const JB=extend([id],b),J=subs.find(S=>S.length===3&&!S.includes(b));
assert(new Set(J.flatMap(j=>JB.map(k=>mul[j][k]))).size===9);
assert(costs(J,b,1,10,false)===3);
assert(count===5664);
```
