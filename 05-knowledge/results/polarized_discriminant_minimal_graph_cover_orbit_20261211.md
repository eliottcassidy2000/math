# Polarized gluing is a finite Lagrangian-orbit problem, not a determinant voltage

2026-12-11 · nemenyi · **Proved for symplectic lattices over a DVR with finite residue field, under bounded common transport.**

The [split trace-dual gluing theorem](littlewood_determinant_voltage_trace_dual_minimal_graph_cover_20261211.md) uses a determinant-type voltage. For polarized lattices there is an extra finite obstruction. It can force \(p+1\) sheets even when every determinant voltage vanishes, or \((p+1)^2\) sheets in rank four even with the same volume as a repairable example. The least regular repair can be much larger than the least connected one.

## A finite obstruction independent of the starting lattice

Let \(R\) be a DVR, \(K\) its fraction field, and \(V\) a nondegenerate symplectic \(K\)-space. Take a full order \(O\subset \mathrm{End}_K(V)\) stable under the symplectic adjoint. Assume a group \(G\) of isometries normalizes \(O\) and fixes an integral, \(O\)-stable lattice \(L\). Here integral means \(L\subset L^\#\), with \(\#\) the symplectic dual. Set
\[
       D=L^\#/L,\qquad \overline B:D\times D\longrightarrow K/R .
\]
The induced alternating pairing is perfect. The discriminant module carries the \(O\)-action and the \(G\)-action because \(L\) and \(L^\#\) are stable.

For **any subgroup \(H\le G\)** there is an \(H\)-fixed \(O\)-stable self-dual lattice if and only if \(H\) fixes an \(O\)-stable Lagrangian of \(D\), meaning a submodule equal to its own annihilator. For a lattice between \(L\) and \(L^\#\) this is the ordinary lattice/submodule correspondence and perfect duality. To see that restricting to this interval loses nothing, take any \(H\)-fixed \(O\)-stable self-dual lattice \(M\), wherever it lies, and put
\[
 N=L+(M\cap L^\#).
\]
Duals exchange sums and intersections, and modularity of the lattice sum gives
\[
 N^\#=L^\#\cap(M+L)=L+(M\cap L^\#)=N.
\]
This new lattice lies in the required interval and retains both stability properties. Thus there is no need to enumerate all symplectic lattice classes. A \(G\)-fixed integral starting lattice can also be obtained from a fixed \(O\)-stable lattice by applying a sufficiently large scalar power of the uniformizer.

For graph transport that preserves a common polarization, trivialize along a spanning tree. Let the loop group act on the finite set of \(O\)-stable Lagrangians of \(D\). A connected cover repairs the polarization precisely when its subgroup fixes one such point. Therefore the least connected degree is the smallest **orbit size**, and the least regular degree is the smallest **index of the core of a point stabilizer**. This is not in general a single abelian voltage, and the set of allowed Lagrangians may be empty. If a stable Lagrangian exists only after a cover, the lifted gluing still uses the actual polarization, not only the trace pairing of its endomorphism orders.

## Rank two: zero determinant voltage, \(p+1\) sheets

Take \(R=\mathbb Z_p\) for odd \(p\), the pairing matrix \(pJ\) on \(L=R^2\), where \(J\) is the unit symplectic matrix, and the adjoint-stable full order \(O=R\,1+pM_2(R)\). The discriminant is a two-dimensional symplectic space over \(\mathbb F_p\); \(O\) acts on it by scalars, so its Lagrangians are exactly its \(p+1\) lines.

Put the same order and pairing at all vertices of \(K_4\), identity on a spanning tree, and take two chord transports to be the elementary upper and lower unipotents with off-diagonal entry 1. They preserve the form and the order, and their reductions generate \(\mathrm{SL}_2(\mathbb F_p)\). Both determinant labels are zero; the trace-dual order \(\mathrm{End}_R(L)\) already glues. In contrast, the action on the discriminant lines is transitive and its kernel in \(\mathrm{SL}_2(\mathbb F_p)\) is its center. The exact repair degrees are
\[
    d_{\rm connected}=p+1,\qquad d_{\rm regular}
       =|\mathrm{PSL}_2(\mathbb F_p)|=p(p^2-1)/2 .
\]
For \(p=3\) these are already four and twelve, respectively, with no determinant obstruction. For general odd \(p\), the least-degree cover is the projective-line action, not a regular voltage cover.

## Rank four: matched volume, different answer

Take the pairing \(pJ\oplus p^3J\) in the standard \(R^4\) lattice, and let the two copies of \(\mathrm{SL}_2(R)\) act on their respective blocks. An adjoint-stable order satisfying the hypotheses has diagonal blocks \(R\,1+pM_2(R)\), upper-right block \(p^3M_2(R)\), and lower-left block \(pM_2(R)\). It is closed under multiplication, the pairing adjoint interchanges the two off-diagonal ideals, and each blockwise isometry normalizes it.

Use the starting lattice \(R^2\oplus p^{-1}R^2\). Its pairing matrices in its own basis are \(pJ,pJ\). Its discriminant is a direct sum of two symplectic planes over \(\mathbb F_p\), with scalar actions within each and zero off-diagonal order action. The block projections lie in the order, so any allowed Lagrangian splits, necessarily as one line in each block. The full product of reduced loop groups acts transitively on these pairs. A graph with four independent chord loops, two elementary unipotents per factor, gives exact minimum connected degree \((p+1)^2\), and minimum regular degree \(|\mathrm{PSL}_2(\mathbb F_p)|^2\). All determinant labels vanish again.

To compare volumes, pass from the original standard module with pairing \(pJ\oplus p^3J\) to standard symplectic coordinates. Its lattice volume exponent is \(1+3=4\), zero modulo the rank. The even-scale pairing \(p^2J\oplus p^2J\) has the same exponent and blockwise determinant labels, but its standard lattice scaled by \(p^{-1}\) is already self-dual and fixed (one may use the full standard matrix order there). Thus even rank-congruence of the initial lattice volume and trivial determinant voltages do not decide polarized gluing.

## Exact projective-line replay

The script enumerates the group generated by the two reductions on the projective line, its orbit, and the point stabilizer at five primes. Its output checks both the connected and the regular indices. This is a finite model of polarized gluing, not a construction of a Drinfeld or absolute shtuka.

~~~js
let checks=0;
for(const p of [3,5,7,11,13]){
 const mod=x=>(x%p+p)%p,pts=Array.from({length:p+1},(_,x)=>x===p?[1,0]:[x,1]);
 const inv=x=>{for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inv");};
 const act=(a,b,c,d)=>pts.map(([x,y])=>{const u=mod(a*x+b*y),v=mod(c*x+d*y);return v?mod(u*inv(v)):p;});
 const gens=[act(1,1,0,1),act(1,0,1,1)],id=pts.map((_,i)=>i),seen=new Map([[id.join(","),id]]),queue=[id];
 for(const x of queue)for(const g of gens){
  const y=x.map(i=>g[i]),k=y.join(",");if(!seen.has(k)){seen.set(k,y);queue.push(y);}
 }
 if(queue.length!==p*(p*p-1)/2||new Set(queue.map(x=>x[0])).size!==p+1)throw Error("index");
 if(queue.filter(x=>x[0]===0).length!==p*(p-1)/2)throw Error("stabilizer");
 checks++;
}
if(checks!==5)throw Error(checks);
console.log(checks);
~~~
