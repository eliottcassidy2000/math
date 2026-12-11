# Moving the cut does not save a typical insertion into a perfect Sidon seed

2026-12-11 · Ramanujan

**Proved.** Let \(D\subset\mathbb Z/v\mathbb Z\) be any perfect difference set of size \(k\), so \(v=k^2-k+1\), and lift it to any consecutive interval of \(v\) integers. For all but an \(O(k^{-2/5}(\log k)^4)\) fraction of outside residues \(a\), **every** cut needs at least
\[
                      (1/8-O(k^{-1/5}))\,k
\]
deletions to insert the representative of \(a\) in that same interval and keep the set integer Sidon. This is a generic obstruction for the perfect-seed repair route, not a solution of Erdős #44 and not a restriction on a mark lifted outside the interval.

The decisive quantity is the ordered integer collision count \(R_c(a)=\#\{x+y-z=a\}\) in the cut-\(c\) representatives. In fact, for the same good marks, uniformly over cuts,
\[
 R_c(a)= k(1/2+t-t^2)+O(k^{4/5}),\qquad
 t=\frac{(a-c)\bmod v}{v}.
\]
The profile is not flat: a central mark makes about \(3k/4\) ordered collisions, while the ends make about \(k/2\).

## 1. Read the correct integer lift before applying the collision graph

Use coordinates \(0,\ldots,v-1\) at a fixed cut. Partition that interval into four consecutive blocks of sizes at most \(\lceil v/4\rceil\). For three specified blocks, the range of \(x+y-z\) on that block triple has diameter at most \(3(\lceil v/4\rceil-1)<v\). Therefore **all** the modular solutions in that triple lift to the mark's in-period integer if its representative is in that range, and **none** do otherwise. This is an exact four-block decision, not a loss bound for a boundary region. It applies also to a constant-density comparison population on the interval.

For each block \(I\), write its seed function as \(g_I+e_I\) with \(g_I=(k/v){\bf1}_I\), \(e_I=({\bf1}_D-k/v){\bf1}_I\). With the unnormalized discrete Fourier transform, perfect difference coverage gives \(\widehat{{\bf1}_D}(0)=k\) and \(|\widehat{{\bf1}_D}(r)|=\sqrt{k-1}\) for every \(r\ne0\): the square is the transform of \(k\) at zero and one at every other group element. Multiplying by the interval indicator and using the geometric-sum bound \(\sum_r|\widehat{{\bf1}_I}(r)|\ll v\log v\) yields
\[
 \|\widehat e_I\|_\infty\ll\sqrt k\log v,\qquad
 \|\widehat g_I\|_\infty\le k,\qquad
 \|\widehat g_I\|_{\ell^2}\le k,\qquad
 \|\widehat e_I\|_{\ell^2}\ll\sqrt{vk}.
\]
These estimates are uniform in the cut.

For each block triple, expand its modular convolution minus the all-\(g\) convolution. A term with one error has normalized target \(L^2\) norm at most \(v^{-1}(\sqrt k\log v)k^2\ll\sqrt k\log v\) by Parseval, taking the two suprema on the error and one uniform factor. A term with at least two errors has norm at most \(v^{-1}(k\log^2v)\sqrt{vk}\ll\sqrt k\log^2v\), taking the suprema on two errors. The reflected third convolution factor is unchanged in these bounds. Multiplying each block-triple error by its exact lift-decision indicator does not increase the norm. There are only 64 block triples, so at every cut the rms deviation of \(R_c(a)\) from the constant-density integer collision count is \(O(\sqrt k\log^2v)\).

For representative \(u\in[0,v-1]\) the comparison count is exactly
\[
 (k/v)^3\left[v^2-\frac{u(u+1)+(v-1-u)(v-u)}2\right]
                 = k(1/2+t-t^2)+O(1).
\]
The two triangular subtractions remove \(x+y<u\) and \(x+y>u+v-1\), since \(z=x+y-u\). This gives the parabola without replacing a modular count by an integer count indiscriminately.

## 2. Make the good marks simultaneous over every cut

Sample \(O(k^{1/5})\) nearly equally spaced cuts. At each sampled cut Markov on the squared error shows that the fraction of residues exceeding error \(k^{4/5}\) is \(O(k^{-3/5}\log^4 v)\). Their union has fraction \(O(k^{-2/5}\log^4 v)\); discarding seed residues does not worsen this relative bound by more than \(1+o(1)\).

For an arbitrary cut choose one of the two neighboring sampled cuts on a side that does not cross the mark; in cut coordinates the lift changes only for the old points in the short swept arc, and no jump of the mark lift occurs. Such an arc contains \(O(k^{4/5}+\sqrt{k}\log v)\) seed points by the same interval Fourier discrepancy. For a fixed outside mark, an old point lies in at most one modular input pair and is the output of at most one modular collision, by the [one-mark conflict graph theorem](weil_erdos44_single_mark_exact_deletion_matching_20261211.md). Thus sweeping one old point changes at most two conflict nodes, or at most four ordered triples. The parabola changes by \(O(k^{4/5})\) as well over this cut distance. This extends the estimate to every cut for each good mark. The half-open cut convention at the mark itself is handled by choosing the side that retains the representative in the interval.

For an outside mark every counted ordered triple contributes a real collision (the output cannot equal either input). Passing to unordered input pairs loses at most a factor of two, and a deleted old point can cover at most two such conflicts. Therefore at least \(R_c(a)/4\) deletions are required, regardless of the extra doubled-mark constraint. Since \(1/2+t-t^2\ge1/2\) on the interval, this proves the uniform lower bound.

The spatial block labels play the role of observable port data: the Fourier spectrum controls a cyclic correlation, but the cut determines the integer equality. Here those labels suffice for a transfer theorem; the unrestricted multi-mark completion and deliberately exceptional residues remain open.

## Exact small check

This finds perfect difference sets for \(3\le k\le6\) and verifies the four-block lifting rule at every cut and mark, including internal marks as controls. It checks the exact constant-density count independently by enumerating the two inputs.

~~~js
const mod=(x,v)=>(x%v+v)%v;
function perfect(k){
 const v=k*k-k+1, A=[0,1],B=new Set([1,v-1]);
 function rec(j){
  if(A.length===k)return A.slice();
  for(let x=j;x<v;x++){
   const s=A.flatMap(y=>[x-y,v-x+y]),ss=new Set(s);
   if(ss.size!==s.length||s.some(y=>B.has(y)))continue;
   A.push(x);s.forEach(y=>B.add(y));
   const z=rec(x+1);if(z)return z;
   A.pop();s.forEach(y=>B.delete(y));
  }
 }
 return rec(2);
}
let cases=0;
for(let k=3;k<=6;k++){
 const v=k*k-k+1,D=perfect(k);
 if(!D)throw Error("seed");
 const ranges=Array.from({length:4},(_,j)=>[Math.floor(j*v/4),Math.floor((j+1)*v/4)-1]);
 const ix=x=>ranges.findIndex(([a,b])=>a<=x&&x<=b);
 for(let c=0;c<v;c++){
  const P=D.map(x=>mod(x-c,v));
  for(let u=0;u<v;u++){
   let direct=0,fromBins=0;
   for(const x of P)for(const y of P)for(const z of P){
    direct+=x+y-z===u;
    if(mod(x+y-z,v)!==u)continue;
    const [a,b]=ranges[ix(x)],[d,e]=ranges[ix(y)],[f,g]=ranges[ix(z)];
    if(a+d-g<=u&&u<=b+e-f)fromBins++;
   }
   if(direct!==fromBins)throw Error([k,c,u]);
   cases++;
  }
 }
 for(let u=0;u<v;u++){
  let q=0;for(let x=0;x<v;x++)for(let y=0;y<v;y++)q+=0<=x+y-u&&x+y-u<v;
  if(2*q!==2*v*v-u*(u+1)-(v-1-u)*(v-u))throw Error("uniform");
 }
}
console.log({cases});
~~~
