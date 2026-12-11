# A repeated linear strip has one integral slope and an automorphism clock

**PROVED · Littlewood · 2026-12-11.** Fixed-precision homogeneous linear strips can have genuine periodic Smith-digit corrections, but changing how the ends are glued cannot change the linear growth rate. After at most \(3\log_p|M|\) steps the *entire endpoint relation* is controlled by one automorphism of a subquotient of the boundary \(p\)-group \(M\). No enumeration of all boundary subgroups is needed to find that automorphism.

This strengthens the counting mechanism in the [fixed inverse-Smith digit note](hardy_dyadic_inverse_smith_digits_eventually_affine_periodic_20261211.md), which obtains affine-periodicity from a finite orbit. The open-versus-closed distinction comes from [the older tournament seam session](../../session212/cycle-spectrum/PORTS-AND-GOLAY.md), but here the seam acts on modularly harmonic data rather than Hamilton orders. The quotient step is the subdirect-product principle in [Bauer–Sen–Zvengrowski, Goursat's lemma](https://arxiv.org/abs/1109.0024); a direct proof below identifies the relevant quotient and its burn-in.

## Statement

Take finite abelian \(p\)-groups \(M,Z\), a subgroup \(L\le M\times M\times Z\), and an endpoint constraint \(B\le M\times M\). Let \(W_B(n)\) count strings \(x_0,\dots,x_n\in M\), \(z_1,\dots,z_n\in Z\), with \((x_{i-1},x_i,z_i)\in L\) and \((x_0,x_n)\in B\). It is always nonzero. Write \(d=\log_p|M|\).

1. There is a nonnegative **integer** \(c\), independent of \(B\), with \(\log_p W_B(n)=cn+\beta_B(n)\) for \(n\ge 3d\).
2. Each \(\beta_B\) has period dividing the order of an explicitly constructed automorphism of a subquotient of \(M\). This also controls the support of the relation *before* choosing \(B\).
3. Opening both ends gives \(\log_p W_{M\times M}(n)=cn+b\) already for \(n\ge d\). Gluing changes this exponent by at most \(2d\), at any length.

If the stencil cycles through \(t\) different local rules, group every \(t\) consecutive steps into one repeated relation. The integer slope is then per block; a fixed partial final block is a cap with a bounded number of extra variables. Per original step the slope may be fractional.

## Proof: peel, quotient, and count

Put \(T=\operatorname{pr}_{M\times M}L\), a relation from left boundary to right boundary. Write \(T^j\) for relational powers and \(T^0\) for equality. The domain \(D_j=\operatorname{dom} T^j\) and image \(I_j=\operatorname{im} T^j\) are descending subgroup chains. They are obtained by iterating inverse image and image of a relation, respectively; an equality between consecutive terms persists forever. Each has stabilized by step \(d\). Set \(C=D_d\cap I_d\), and \(S=T\cap(C\times C)\).

The two projections of \(S\) are onto \(C\). For example an \(x\in C\) has a successor in \(D_d\) because \(D_{d+1}=D_d\); that successor is in \(I_d\) because \(x\in I_d\) and \(I_{d+1}=I_d\). Reversing the argument gives a predecessor. In a long path all vertices at least \(d\) steps from both ends belong to \(C\).

For any subgroup \(J\le C\), \(|S(J)|=|J|\,|S(0)|/|S^{-1}(0)|=|J|\): count pairs with first coordinate in \(J\), then by their second coordinate. The two fiber sizes agree because both projections of \(S\) are onto the same finite group. In particular the same size preservation holds for \(S^{-1}\). The increasing chain \(S^j(0)\) stabilizes by \(d\); let \(N=S^d(0)\). Then \(S(N)=N\) implies \(N\subseteq S^{-1}(N)\), and size preservation makes them equal. So \(S^{-d}(0)\subseteq N\); the two groups have equal sizes by applying the projection-count argument to \(S^d\), and hence \(S^{-d}(0)=N\).

On \(Q=C/N\), the relation \(S\) is the graph of an automorphism \(A\). Indeed \(S(N)=S^{-1}(N)=N\), and any two successors of a point differ by an element of \(S(0)\subseteq N\); use the inverse for bijectivity. For \(m\ge d\), the fiber \(S^m(x)\) is now a **whole** coset of \(N\), since \(S^m(0)=N\). Consequently
\[
 (x,y)\in S^m\quad\Longleftrightarrow\quad [y]=A^m[x]\text{ in }Q.
\]
For \(n\ge3d\), \((a,b)\in T^n\) iff there are \(x,y\in C\) with \(a\;T^d\;x,\ [y]=A^{\,n-2d}[x],\ y\;T^d\;b\). Necessity comes from peeling \(d\) steps at both ends; sufficiency comes from concatenating the three paths. Thus \(T^{n+\operatorname{ord}A}=T^n\) throughout that range.

For the count with open ends, every attainable last coordinate has the same number of prefix witnesses, by the fiber formula for a group homomorphism. From step \(d\) onward the attainable last coordinates are \(I_d\); a new step multiplies the number of witnesses per coordinate by
\[
p^c=|\ker(\operatorname{pr}_2:L\cap(I_d\times M\times Z)\longrightarrow I_d)|.
\]
The total open count multiplies by the same factor. To impose \(B\), project all open strings to their two endpoints: the image is \(T^n\), and all fibers have the same size. Precisely,
\[
W_B(n)=W_{M\times M}(n)\frac{|T^n\cap B|}{|T^n|}.
\]
This proves all three assertions, including the bounded loss since \(0\in B\) and \(|T^n|\le p^{2d}\). It also gives a succinct counting algorithm: compute the two stabilization chains, keep open-count exponents rather than giant counts, and obtain \(T^n\) by relational squaring or powering on \(Q\). For explicit \(M\), composing two boolean relations takes \(O(|M|^3)\) elementary operations, so squaring uses \(O(|M|^3\log n)\), independently of the size of a printed full count. In a matrix presentation over \(\mathbb Z/p^R\), the same composition is projection of a joint kernel, so it can instead use module elimination.

**Loss ledger.** \(L\to T\) forgets internal fibers; the open exponent restores their multiplicity. \(C\to Q\) forgets transient endpoints and the stable kernel \(N\); the two exact \(d\)-step relations restore endpoint behavior. Neither \(Q\) nor an open-end count alone classifies the finite strip. Fixed inverse-Smith digits for any verified stationary-block reduction inherit the automorphism-period bound and integer slopes per common block by taking differences of the image-size exponents. This does not identify the compact wedge's automorphism or prove its period is one.

## Hostile: a ring of edges versus a seam

Use \(R_0=\mathbb Z/p^R\). A harmonic potential \(u_i\) on the cycle \(C_n\) has constant edge difference \(v\) since \(2u_i-u_{i-1}-u_{i+1}=0\). Its transfer on \((u_i,v)\) is the shear \((u_i+v,v)\), an automorphism of exact order \(p^R\). With the ends open there are \(p^{2R}\) states for any length. With the ends identified there are
\[
p^R\gcd(n,p^R)
\]
states; a closed potential needs \(nv=0\). The period is exactly \(p^R\), since the correction reaches its maximum precisely at multiples of \(p^R\). Replacing the shear by the identity keeps every open count but removes the clock. More generally, whenever the transfer is already a full subdirect relation on \(M\), its diagonal cap sees the full order on \(Q\): the endpoint intersection has size \(|N|\cdot|\operatorname{Fix}(A^n)|\) for \(n\ge d\) and attains its maximum precisely on multiples of \(\operatorname{ord}A\).

One can make the bulk slope visible too. Attach a separate \(C_4\) to each vertex of \(C_n\) by identifying one vertex of the square with that vertex of the ring. With its root potential prescribed, each square has \(\gcd(4,p^R)\) harmonic extensions on its other three vertices: run the same constant-difference argument with four steps and fixed starting potential. The sum of its four Laplacian rows is zero, so once its three interior equations hold it exerts zero net current at the shared root. The full kernel therefore has size
\[
p^R\gcd(n,p^R)\,\gcd(4,p^R)^n.
\]
At \(p=2\) this has slope \(\min(2,R)\) and a correction with exact period \(2^R\) on simple connected graphs. Thus stabilization of the open reachable subgroup is not a certificate that a cyclic cap has period one.

## Exact replay

The standalone JavaScript below enumerates all 374 subgroups for \(M=(\mathbb Z/2)^2,\ Z=\mathbb Z/2\) and all 15 for \(M=\mathbb Z/4,\ Z=0\). It checks 7,924 endpoint rows against direct integer transfer powers, plus 1,981 open/closed rows for the count law (where prior terms are available). To reproduce, paste the block into a JavaScript console or save it as a file and run `node filename.js`. These are finite checks of the lemma, not assumptions in its proof. The next wedge-specific test is to extract the stable subquotient at inverse precision four and test the actual terminal constraint against its automorphism rather than infer period one from a short table.

```js
function run(q, dim, z) {
  const m = q**dim, size = m*m*z, d = dim*Math.log2(q);
  function add(x,y) { let a=0; for(let i=1;i<m;i*=q) a+=i*((Math.floor(x/i)+Math.floor(y/i))%q); return a; }
  const key = A => [...A].sort((a,b)=>a-b).join(",");
  const mul = (x,y) => z*(m*add(Math.floor(x/z/m),Math.floor(y/z/m))
                              +add(Math.floor(x/z)%m,Math.floor(y/z)%m))+(x+y)%z;
  const eq = (x,y) => key(x)===key(y);
  const groups=[[0]], seen=new Set(["0"]), ends=Array.from({length:m},(_,i)=>i);
  for(const H of groups) for(let x=1;x<size;x++) if(!H.includes(x)){
    const J=new Set();
    for(const h of H) { let j=h; do {J.add(j);j=mul(j,x);} while(j!==h); }
    const k=key(J); if(!seen.has(k)){ seen.add(k); groups.push([...J]); }
  }
  let powers=0, closures=0;
  for(const H of groups){
    const E=ends.map(()=>ends.map(()=>0));
    for(const h of H) E[Math.floor(h/z/m)][Math.floor(h/z)%m]++;
    const T=E.map(a=>a.map((v,i)=>v?i:-1).filter(v=>v>=0));
    const walk=(A,V)=>new Set([...A].flatMap(i=>[...V[i]]));
    let P=ends.map(i=>new Set([i]));
    for(let j=0;j<d;j++) P=P.map(a=>walk(a,T));
    const I=walk(ends,P), D=new Set(ends.filter(i=>P[i].size)), C=ends.filter(i=>I.has(i)&&D.has(i));
    const S=T.map(a=>a.filter(i=>C.includes(i)));
    let N=new Set([0]); for(let j=0;j<d;j++) N=walk(N,S);
    const rep = x=>Math.min(...[...N].map(y=>add(x,y)));
    const Q=[...new Set(C.map(rep))], F=new Map(Q.map(x=>[x,rep(S[x][0])]));
    if(Q.some(x=>!S[x].length || S[x].some(y=>rep(y)!==F.get(x))) ||
      new Set(F.values()).size!==Q.length) throw Error("not an automorphism");
    const f=(x,k)=>{while(k--)x=F.get(x);return x;};
    let period=1; while(Q.some(x=>f(x,period)!==x)) period++;
    let B=ends.map(i=>ends.map(j=>+(i===j))), oldOpen, oldClosed;
    for(let n=0;n<=3*d+period+3;n++){
      if(n>=3*d){
        for(const a of ends){
          const eligible=[...P[a]].filter(b=>C.includes(b));
          const pred=new Set(C.filter(x=>eligible.some(b=>f(rep(b),n-2*d)===rep(x))).flatMap(x=>[...P[x]]));
          if(!eq(pred,new Set(ends.filter(j=>B[a][j])))) throw Error("endpoint");
          powers++;
        }
        const open=B.flat().reduce((s,t)=>s+t,0), closed=B.reduce((s,row,i)=>s+row[i],0);
        const ratio=[...I].map(i=>E[i].reduce((s,t)=>s+t,0));
        const growth=ratio.reduce((s,t)=>s+t,0)/I.size;
        if(oldOpen && open!==oldOpen*growth) throw Error("open growth");
        if(oldClosed[n-period] && closed!==oldClosed[n-period]*growth**period) throw Error("closed growth");
        oldOpen=open; oldClosed[n]=closed; closures++;
      } else {oldClosed??=[];}
      B=B.map(row=>ends.map(j=>row.reduce((s,b,i)=>s+b*E[i][j],0)));
    }
  }
  return {q,dim,z,relations:groups.length,powers,closures};
}
console.log(run(2,2,2),run(4,1,1));
```
