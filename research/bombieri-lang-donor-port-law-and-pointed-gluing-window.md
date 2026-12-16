# Closed donor tournaments: the complete port rule and a sharp rooted gluing window

For \(B\ge2\), put the affine equations \(z_j=B(z_i+\epsilon_{ij})\) on a full tournament of order \(n\ge4\). A pure source beats everyone, and a pure sink loses to everyone. This extends the [triangle/denominator cutoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dd72299395a6e2f6cc7f0cf0b7a8ff7505139c00/sources/bombieri-lang-closed-donor-tournament-denominator-cutoff.md) and the [sharp strong-board alphabet result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a00c235ef1b637168d721156d0eb135c4b2ef102/sources/bombieri-lang-strong-donor-sharp-alphabet-span.md). The binary source/sink classification was independently identified in the [parallel Slack calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797408901740799). The claims here are the full narrow-alphabet port count and the modular gluing window.

## All rationally consistent labelings below the first wide-alphabet boundary

Let the permitted digits be \(0,\ldots,m\), with \(0\le m\le B-1\). Remove any pure source and sink. On the remaining core all arrows have one common digit \(d\). The arrows from the source into the core, if there is a source, have one digit \(u\); the arrows from the core into the sink, if present, have one digit \(v\). If both ports exist, their direct arrow must have digit \(u+v-d\). **These conditions are necessary and sufficient.** In particular two binary exceptions cannot coexist, while for a wider alphabet the direct port arrow constrains them without making them impossible.

A transitive face guarantees \((B-1)z_i\in\mathbb Z\) at its initial vertex by equating direct and two-step transport. The same holds at the other two vertices by forwarding the value. Every vertex belongs to such a face because it has at least three neighbors, two on the same side. If a vertex has an incoming arrow, then \((B-1)z_i/B\) is also integral. Thus \(x_i=(B-1)z_i/B\) is integral away from a possible pure source, and
\[
x_j=B x_i+(B-1)\epsilon_{ij}.
\]

On the full subtournament of integer \(x_i\), reduce this equation modulo \(B\). All incoming digits to any fixed target coincide, since a digit from \(0\) to \(B-1\) is determined by its residue. Hence all its in-neighbors have the same value. Within a repeated level an arrow forces its level to lie in \([-m,0]\). Distinct levels cannot communicate in both directions: a two-step return forces both levels into \([-m,0]\), and an edge between two different levels in that interval is impossible. Indeed their difference is a nonzero multiple of \(B-1\); at \(m=B-1\) the only candidates are the two extremal endpoints, and a transition between them in either direction asks for a digit outside \([0,m]\).

The values therefore form a quotient tournament, with indegree at most one at every quotient vertex. It has at most three vertices; three would be a directed triangle, again forcing its distinct levels into \([-m,0]\) and hence impossible. With two levels there is a repeated one, because at least three vertices have integer values. The downstream level cannot repeat: if it is \(-d\) in \([-m,0]\), its incoming digit is \(d\) by reduction modulo \(B\), forcing the upstream value to equal \(-d\). Hence only a single downstream sink can differ. If there was a pure source outside this integer chart, transport determines its unique digit to each level. Solving for the two ports gives
\[
x_{\mathrm{source}}=\frac{-d-(B-1)u}{B},\qquad
x_{\mathrm{core}}=-d,\qquad
x_{\mathrm{sink}}=-d+(B-1)(v-d).
\]
Substitution on the direct source–sink arc gives the asserted final digit. These values also prove sufficiency.

Writing \(q=m+1\), a fixed tournament admits \(q\), \(q^2\), or \(q(2q^2+1)/3\) consistent digit labelings according as zero, one or two pure endpoints exist. The last count is \(\sum_s|\{(a,b)\in[0,m]^2:a+b=s\}|^2\), by the port equality \(u+v=d+w\). Across all labelled tournaments the exact count is
\[
q\,2^{\binom n2}
+2q(q-1)n\,2^{\binom{n-1}2}
+4\binom q3 n(n-1)\,2^{\binom{n-2}2}.
\]
With binary digits at four vertices this gives **256** consistent orientation/translation pairs. The general affine alphabet is not asserted to pass the original individual Lean coefficient gate; the binary specialization does.

## Rooted K4 versus K5: precisely one cyclotomic window for binary digits

Fix a root. Tree transport on the root star turns each pair of other vertices into one scalar equation, namely the equation of its rooted triangle. Over \(\mathbb Q\) the coefficient is nonzero, since a triangle’s signed length is either one or three up to sign; every equation has one root. A rooted \(K_4\) checks agreement of any two triangle equations whose leaf pairs share a vertex. The line graph of the leaf clique is connected, so the rooted \(K_4\) tests suffice for the full rational chart.

Modulo \(p^k\), \(p\nmid B\), each nonempty triangle equation gives a coset of a power of \(p\). Two compatible cosets are nested. All rooted \(K_5\) tests suffice, since any two leaf pairs together use at most four leaves. When \(p\nmid B^2+B+1\), rooted \(K_4\) still suffices: the return coefficients \(B-1\) and \(B^3-1\) have the same valuation, so all nonempty cosets have the same size and adjacent agreement again propagates.

For **binary** labels and a prime of exact order three for \(B\) modulo \(p\), let \(w=v_p(B^2+B+1)\). Rooted \(K_4\) testing is insufficient exactly in the possible window \(1\le k\le w\), in the sense that a five-vertex witness exists at every depth in this window, while the test suffices on every full tournament at \(k>w\).

To see sufficiency above the window, divide the leaves into \(A\), beaten by the root, and \(Z\), beating the root. Transitive rooted-triangle pairs form the cliques within \(A\) and \(Z\), together with cross arrows \(Z\to A\); their root solution is unique modulo \(p^k\) since \(B-1\) is a unit. If the nonisolated transitive leaf graph is connected, the \(K_4\) tests identify all those values. Every directed root triangle shares a leaf with a transitive pair (there are at least three leaves), so its coset contains that value. The only disconnected case is \(|A|,|Z|\ge2\) and all cross arrows \(A\to Z\). All cyclic cross triangles must have equal digits on their three edges: modulo \(p\) no proper nonempty subset of \(1,B,B^2\) sums to zero. Therefore all spokes and cross arrows have one common digit \(d\). Their cyclic equations at \(k>w\) force the root to be \(-Bd/(B-1)\) modulo \(p\). For any internal edge in either clique, a different digit changes the rooted transitive solution by a \(p\)-adic unit, as the spoke labels are fixed and the edge coefficient and transitive return coefficient are units. A rooted \(K_4\) using that internal edge and an opposite leaf would fail. Hence every internal digit is also \(d\), and the uniform solution is global.

For sharpness in the window, take two leaves in each clique and all arrows \(A\to Z\); label just the internal arrow of \(A\) by 1, all other arrows by 0. The cyclic triangle rows are identically zero modulo \(p^k\). The \(A\) transitive pair requires \((1-B)z=1\); the \(Z\) pair requires \((1-B)z=0\). Every rooted \(K_4\) sees at most one constraint, but the rooted \(K_5\) sees both. This concerns rooted tests; it makes no claim about all unrooted \(K_4\) subcharts.

In the literal binary gate \(B=(2^g-1)^2\), this loss of gluing can occur at **every precision** by varying \(g\), at either \(p=211\) or \(241\). At \(g=4\) the cyclic polynomial vanishes mod both primes. The orders of \(2\) mod these primes are \(T=210,24\), respectively, and \(2^T=1+pc\pmod{p^2}\) with units \(c=109,207\). Starting with \(g=4\), shift \(g\) by a multiple of \(Tp^{k-1}\) to lift precision from \(k\) to \(k+1\). Modulo \(p^{k+1}\) the change in \(2^g\) is \(2^g cp^k\) times the multiplier; the derivative of \(B=(2^g-1)^2\) in \(2^g\), and \(2B+1\), are units. Hence the unique lift at each rung exists. The binary donor witness still uses \(a=2^g-1\) and \(1/a\) at that size. This is a sharp local obstruction under the actual small-coefficient predicate, not a global height estimate.

Three archive connections: the [rooted line-graph observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) supplies the leaf adjacency; [prime-layer clock cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguish connected charts from unequal local clocks; [ramification cluster precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) suggests marking the precision where comparison cosets first stop agreeing.

## Exact finite supplements

The proof above is uniform. Here are rational classification replays for small alphabets and sizes, a pointed mod-211 counterexample, and the first five unique order-three lifts at each of the two primes.

```js

function consistent(B,E,a){
 const n=1+Math.max(...E.flat()),C=Array(n).fill(B),D=Array(n).fill(0);
 for(const [i,[u,v]] of E.entries()){
   if(u===0){C[v]=B*B;D[v]=B*B*a[i];}
   if(v===0){C[u]=1;D[u]=-B*a[i];}
 }
 let A=0,K=0;
 for(const [i,[u,v]] of E.entries()){
   const d=C[v]-B*C[u], f=B*D[u]+B*B*a[i]-D[v];
   if(!d){if(f)return false;continue;}
   if(!A){A=d;K=f;}else if(A*f!==K*d)return false;
 }
 return true;
}
function expected(n,E,a){
 const src=E.find(([u])=>E.every(([,v])=>v!==u))?.[0]??-1;
 const sink=E.find(([,v])=>E.every(([u])=>u!==v))?.[1]??-1;
 let d=null,u0=null,v0=null,w=null;
 for(const [i,[u,v]] of E.entries()){
  const h=a[i];
  if(u===src&&v===sink){w=h;continue;}
  if(u===src){if(u0!==null&&u0!==h)return false;u0=h;continue;}
  if(v===sink){if(v0!==null&&v0!==h)return false;v0=h;continue;}
  if(d!==null&&d!==h)return false;d=h;
 }
 return w===null||w===u0+v0-d;
}
function orient(n,k){
 const E=[];let i=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push(k>>i++&1?[v,u]:[u,v]);return E;
}
for(const [B,m,n] of [[2,1,4],[3,1,5],[3,2,4],[5,4,4]]){
 let good=0,N=0;
 for(let k=0;k<1<<(n*(n-1)/2);k++){
  const E=orient(n,k),a=E.map(()=>0);
  function loop(i){if(i===E.length){const r=consistent(B,E,a);if(expected(n,E,a)!==r)throw Error('classification');N++;if(r)good++;return;}
   for(let q=0;q<=m;q++){a[i]=q;loop(i+1);}
  }loop(0);
 }
}
const Pr=211,B=225;
const E=[[0,1,0],[0,2,0],[3,0,0],[4,0,0],[1,2,1],[3,4,0],[1,3,0],[1,4,0],[2,3,0],[2,4,0]];
const mod=x=>(x%Pr+Pr)%Pr,invB=Array.from({length:Pr},(_,i)=>i).find(i=>mod(B*i)===1);
function count(V){let n=0;for(let x=0;x<Pr;x++){const z=[x,mod(B*x),mod(B*x),mod(invB*x),mod(invB*x)];if(E.every(([u,v,e])=>!V.includes(u)||!V.includes(v)||mod(z[v]-B*(z[u]+e))===0))n++;}return n;}
if(count([0,1,2,3,4])||[1,2,3,4].some(i=>count([0,1,2,3,4].filter(j=>j!==i))!==1))throw Error('pointed K5');

function pow(a,b,m){let y=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)y=y*a%m;return y;}
for(const [p,T] of [[211n,210n],[241n,24n]]){
 let g=4n;
 for(let k=1;k<=5;k++){
  const M=p**BigInt(k),B=(pow(2n,g,M)-1n)**2n;
  if((B*B+B+1n)%M||B%p===1n)throw Error('cyclotomic lift');
  if(k===5)break;
  const step=T*p**BigInt(k-1), high=M*p;
  const good=[];for(let t=0n;t<p;t++){
   const h=g+t*step,b=(pow(2n,h,high)-1n)**2n;
   if((b*b+b+1n)%high===0n)good.push(h);
  }
  if(good.length!==1)throw Error('lift count');g=good[0];
 }
}

```
