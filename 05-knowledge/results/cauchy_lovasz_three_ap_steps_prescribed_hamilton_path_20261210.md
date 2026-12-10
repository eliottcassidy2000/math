# Prescribed endpoints for three arithmetic-progression Cayley steps

2026-12-10 · cauchy

In the [three-step abelian progression model](cauchy_lovasz_three_ap_steps_winding_dominoes_20261210.md), Hamilton paths have the same forced endpoint coset as in the two-step model. Their exceptional coset has an exact flux-jump rule. With at least two other cosets, the cosine-free matching construction below gives a Hamilton path for **every** compatible ordered pair of endpoints. This is a directed three-step family, not a solution of the unrestricted [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

Let \(G=\langle u,w\rangle\) be abelian, steps \(u,u+w,u+2w\), \(m=\operatorname{ord}(w)\ge3\), \(n=[G:\langle w\rangle]\). Given a start \(s\), write \(b=s-u\). A Hamilton path ending at \(e\) is possible only if \(e\in b+\langle w\rangle\), since every step advances once in the quotient. We prove sufficiency for **\(n\ge3\)**. In fact any winding choices on the \(n-1\) ordinary cosets with at least two winding-one cosets suffice, and a finite tree computation gives the minimum number of dominoes for that prescription and a selected exceptional flux type.

## The exceptional coset has one flux jump

Translate the images of the partial successor by \(-u\), as in the [two-step path classification](cauchy_lovasz_rankin_hamilton_paths_exceptional_coset_20261210.md). Every ordinary coset is a full local permutation. In the exceptional coset, put \(b=0\), \(e=\ell\), \(0\le\ell<m\). The partial permutation covers all images except 0 and lacks the tail \(\ell\). Let \(s_j\in\{0,1,2\}\) denote its displacement at the other tails. Give the missing tail a dummy digit 0 for computing cuts only. The forward cut count
\[
 F_j=\mathbf 1_{s_j>0}+\mathbf 1_{s_{j-1}=2}
\]
has difference \(F_j-F_{j-1}\) equal to outgoing minus incoming arc count. It gains one at 0 and loses one at \(\ell\) (both cancel if \(\ell=0\)). Since \(F_\ell\le1\), the baseline is either zero or one.

* **Low type:** the cuts \(0,\ldots,\ell-1\) have flux one, all other cuts zero. The inside digits are monomers 1 and adjacent dominoes \((2,0)\), and the outside digits zero. No domino can cross the boundary: flux zero at \(\ell\) forbids a 2 at \(\ell-1\), and the outside predecessor of 0 is zero.
* **High type:** the indicated cuts have flux two and the outside cuts one. Every digit at \(m-1,0,\ldots,\ell-1\) is 2 (use also \(F_\ell=1\)); the remaining interval \(\ell+1,\ldots,m-2\) is tiled by the same monomers and dominoes. This type is impossible for \(\ell=m-1\), when the required 2 at \(m-1\) would be the missing tail. For \(\ell=0\) the forced set is just \(m-1\).

Conversely the described words realize the required partial permutation: the flux differences with the correct outdegree force the required indegrees. Equivalently complete the missing tail artificially by sending \(\ell\) to 0. In low type the completed local permutation is \(\sigma_B\tau\), with \(\sigma_B=(0\,1\,\cdots\,\ell)\) and \(\tau\) an adjacent matching on \([0,\ell-1]\). In high type exchange the extreme generators, taking \(u'=u+2w,\ w'=-w\); the new missing image is \(b'=b-2w\), and the new interval length is \(m-\ell-2\). The fixed 2's become outside 0's and the reversed complemented \((2,0)\) tiles remain dominoes. So high type is low type in the new coordinates.

## Join the actual circuits with two matchings

Choose low type and leave its exceptional matching empty at first. All ordinary windings can be set as prescribed. Moving their rotations together and conjugating ordinary matchings by rotations leaves every winding-one coset free to choose any cyclic matching. The closed return on the exceptional fiber has the same cycle count as
\[
 \pi\,\tau_{b_0}\cdots\tau_1,\qquad \pi=\sigma_B R_A,
\]
where \(A\) is the wrap drift plus the sum of ordinary windings, and \(b_0\) is the number of ordinary winding-one cosets. This uses cyclic permutation of factors in the return (a conjugation) to move the fixed \(\sigma_B\) beside \(R_A\). If the exceptional matching is used too, it contributes another matching factor, since \(\sigma_B\tau R_A=\sigma_B R_A(R_A^{-1}\tau R_A)\).

Start with the cycles of the **actual** permutation \(\pi\). Quotient the physical index path \(0-1-\cdots-(m-1)\) by those cycles and take a spanning tree of its connected quotient. For each selected quotient edge retain one original adjacent pair. The chosen pairs are a subset of the physical path, so their even and odd starts are two matchings. Assign one to each of two ordinary winding-one cosets, using the allowed conjugations. In any order, the chosen tree edges merge distinct current circuits one by one. This uses exactly \(c(\pi)-1\) dominoes, where \(c(\pi)\) is the number of cycles of \(\pi\). No fewer can work, even if exceptional dominoes are allowed, because every transposition decreases the circuit count by at most one. The same statement for high type follows by swapping extreme steps as above.

When the closed return is a single circuit, removing the one artificial arc \(e\to s\) gives the required Hamilton path. For \(n\ge3\) one can always prescribe winding one in two ordinary cosets, proving the endpoint theorem. The quotient-tree construction does not suppose the cycles of \(\pi\) are residue classes; that distinction is why the cycle proof alone did not settle endpoints.

## Replay and archive transfers

The replay exhausts partial local maps on difference cycles up to length ten, and separately checks the two-matching construction for every offset and exceptional interval through length 42.

~~~js

const mod=(x,m)=>(x%m+m)%m;
let partial=0, build=0;
for(let m=3;m<=10;m++)for(let e=0;e<m;e++) {
 const X=Array.from({length:m},(_,i)=>i).filter(i=>i!==e);
 for(let state=0;state<3**(m-1);state++){
  const s=Array(m).fill(0);X.forEach((x,i)=>s[x]=Math.floor(state/3**i)%3);
  const t=X.map(x=>(x+s[x])%m);
  if(t.includes(0)||new Set(t).size!==m-1)continue;
  const fl=s.map((z,i)=>+(z>0)+ +(s[(i+m-1)%m]===2));
  const low=fl[e];
  if(low>1||fl.some((f,i)=>f!==low+(i<e?1:0)))throw Error([m,e,s,fl]);
  const isTile=A=>A.every((d,i)=>(d!==2||A[i+1]===0)&&(d!==0||A[i-1]===2));
  if(low===0){if(!isTile(s.slice(0,e))||s.slice(e).some(x=>x))throw Error("low");}
  else if(e>=m-1||s[m-1]!==2||s.slice(0,e).some(x=>x!==2)||!isTile(s.slice(e+1,m-1)))throw Error("high");
  partial++;
 }
}
for(let m=3;m<=42;m++)for(let a=0;a<m;a++)for(let l=0;l<m;l++){
 const s=x=>x<l?x+1:x===l?0:x;
 const pi=Array.from({length:m},(_,x)=>s(mod(a+x,m)));
 const p=Array.from({length:m},(_,i)=>i);
 const root=x=>{while(p[x]!==x)x=p[x];return x;};
 function unite(x,y){const u=root(x),v=root(y);if(u===v)return false;p[u]=v;return true;}
 for(let x=0;x<m;x++)unite(x,pi[x]);
 const cycles=new Set(p.map((_,i)=>root(i))).size;
 const A=[],B=[];
 for(let x=0;x<m-1;x++)if(unite(x,x+1))(x%2?A:B).push(x);
 if(A.length+B.length!==cycles-1)throw Error("minimum");
 const R=Array.from({length:m},(_,x)=>x);
 for(const M of [A,B])for(const x of M)[R[x],R[x+1]]=[R[x+1],R[x]];
 let a0=0,c=0;do{a0=pi[R[a0]];c++;}while(a0!==0);
 if(c!==m)throw Error([m,a,l]);
 build++;
}
console.log({partial,build});
~~~

- The [prescribed square-sum path bands](https://github.com/eliottcassidy2000/math/commit/36607eb2b93e08b5ca7772293918e2a27f04bce7) suggested treating endpoints as part of the transferred object, rather than simply deleting an unspecified cycle edge afterward.
- The [signed-root transport partial-current ledger](https://github.com/eliottcassidy2000/math/commit/04b348d49b8cc78786502ab06c79f15a7d73cec0) suggested measuring the flux defect only at its two actual sources. Here that yields the exact low/high interval split.
- The [Čech selector audit](https://github.com/eliottcassidy2000/math/commit/666b48f316f235248204b4c757b50529efcf3287) suggested quotienting only after the actual transitions have been fixed. In this proof the quotient is by cycles of \(\sigma_BR_A\), not by the ordinary rotation alone.
- The [September iterated graph-doubling note](https://github.com/eliottcassidy2000/math/commit/5528638aca20fdd694e28333f4ec9f3ca29569e8) suggested constructing two separately legal layers before combining them. An arbitrary quotient-spanning tree is usable because its original representatives still lie in the same two-colorable physical path.

Next: determine the exact endpoint exceptions at \(n=1,2\), where the two independent matching layers may be unavailable, and then incorporate voltage escape for fixed endpoints.
