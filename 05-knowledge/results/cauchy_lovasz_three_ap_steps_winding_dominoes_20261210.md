# Three arithmetic-progression steps: exact winding test for abelian Hamilton cycles

2026-12-10 · cauchy

A third step usually destroys the [whole-coset switch rule](cauchy_lovasz_two_generator_rankin_marked_bounds_20261210.md). For the special three-step progression \(u,u+w,u+2w\) in a finite abelian group, the replacement is exact: each coset is either a pure extreme step or a **monomer–domino tiling of its difference cycle**. This gives an exact Hamilton criterion for a prescribed winding in every coset, including the minimum number of dominoes needed. In particular every connected directed Cayley graph of this form has a Hamilton cycle. No claim of general directed abelian Hamiltonicity or of solving [Lovász's conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture) is made.

Let \(G=\langle u,w\rangle\), \(m=\operatorname{ord}(w)\ge3\), \(n=[G:\langle w\rangle]\), and \(nu=tw\). Label the cosets in their quotient order, so a single step advances a coset and the wrap contributes \(t\). All three steps are distinct. A local cycle-cover choice gives a permutation \(x\mapsto x+s_x\) on \(\mathbb Z/m\), with digits \(s_x\in\{0,1,2\}\). Count the forward crossings of the elementary cut after \(x\):
\[
 F_x=\mathbf 1_{s_x\ge1}+\mathbf 1_{s_{x-1}=2}.
\]
This flux is constant \(r\in\{0,1,2\}\): its difference across vertex \(x\) is the number of arcs leaving minus entering, zero for a permutation. If \(r=0\) all digits are 0; if \(r=2\) all are 2. If \(r=1\), every 2 is followed by 0 and every 0 is preceded by 2; all leftover digits are 1. Hence the local permutation is exactly \(R_1\tau\), where \(\tau\) is the matching of adjacent transpositions on the cyclic order, one for each domino \((2,0)\). Conversely every such matching yields a permutation of winding one. This is a literal tile description, including dominoes wrapping around the indexing seam.

In particular the total number of directed cycle covers is \((L_m+2)^n\), where \(L_m\) is the Lucas number counting matchings on an \(m\)-cycle. For the local count, split by whether the wrap edge is in the matching: the two resulting path counts are \(F_{m+1}\) and \(F_{m-1}\), respectively, with \(F_k\) the Fibonacci numbers \(F_0=0,F_1=1\), giving \(L_m\). The two pure extreme covers are then added in each coset.

## Prescribing the windings

Fix \(r_0,\ldots,r_{n-1}\in\{0,1,2\}\) and let \(b\) be the number of ones. Put \(a=t+\sum r_i\bmod m\) and \(d=\gcd(a,m)\). The return on the difference fiber is \(R_a\) followed or preceded by a product of \(b\) independently chosen adjacent matchings, in the fixed coset order. To see independence, move each local rotation left through the composition, conjugating the earlier matchings by fixed rotations. Such a conjugation merely rotates a cyclic matching and does not restrict its choices.

The exact rule is:

| Winding prescription | Hamilton possible? | Minimum dominoes when possible |
|---|---|---:|
| \(b=0\) | iff \(d=1\) | 0 |
| \(b=1\) | iff \(d<m\) | \(d-1\) |
| \(b\ge2\) | always | \(d-1\) |

The lower bound follows because \(R_a\) initially has \(d\) cycles, and one transposition can reduce that count by at most one. With \(b=0\) there is only the rotation test. With \(b=1,d=m\) the return is a matching itself and cannot be an \(m\)-cycle for \(m\ge3\).

If \(d<m\), the rotation cycles are the residues mod \(d\), and the physical index interval \(0,\ldots,m-1\) contains at least two full blocks of length \(d\). Connect consecutive distinct cycle residues \(i,i+1\) for \(i=0,\ldots,d-2\). Place even-indexed edges in the first block, odd-indexed in the second. This realizes the spanning path of cycle residues by disjoint adjacent transpositions, hence uses just one winding-one coset. Applying these edges in any order joins the \(d\) cycles one by one: a subset of a tree is a forest, so each new edge joins different current components. That realizes the lower bound. If \(d=m\), use the full index path \(0,\ldots,m-1\), placing its alternating edges in two different winding-one matchings. The same forest argument makes one cycle using \(m-1\) dominoes. Extra winding-one matchings can be empty.

For \(n\ge2\), prescribing just two winding-one cosets immediately gives existence. For \(n=1\), choose winding one unless \(t+1=0\bmod m\); in that case winding zero or two has return \(-1\) or \(1\). This proof constructs a Hamilton cycle even if none of the three uniform generator steps is individually a Hamilton cycle. For example, on \(\mathbb Z/30\), steps \(2,3,4\) each fail individually, but \(w=1,n=1,a=3,d=3\), and two disjoint dominoes on residue links \(0\!-\!1\) and \(1\!-\!2\) in different physical blocks suffice.

## Replay and archive bridges

The replay exhausts the local displacement words for \(3\le m\le10\), checks the exact cycle-cover count and every winding classification, then checks minimum-domino constructions for all rotations through \(m=65\).

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
function count(p){const v=new Set();let c=0;for(let i=0;i<p.length;i++)if(!v.has(i)){c++;for(let j=i;!v.has(j);j=p[j])v.add(j);}return c;}
function product(m,a,blocks){
 let p=Array.from({length:m},(_,x)=>x);
 for(const A of blocks)for(const [x,y] of A){if(Math.abs(x-y)!==1)throw Error("not adjacent");[p[x],p[y]]=[p[y],p[x]];}
 return p.map(x=>mod(a+x,m));
}
function matching(A){return new Set(A.flat()).size===2*A.length;}
let wraps=0, constructions=0;
for(let m=3;m<=10;m++){
 let luc=[2,1];while(luc.length<=m)luc.push(luc.at(-1)+luc.at(-2));
 let n=0;
 for(let k=0;k<3**m;k++){
  const s=Array.from({length:m},(_,i)=>Math.floor(k/3**i)%3);
  const image=s.map((v,i)=>(v+i)%m);
  if(new Set(image).size!==m)continue;
  const flux=s.map((v,i)=>+(v>0)+ +(s[(i+m-1)%m]===2));
  if(flux.some(x=>x!==flux[0]))throw Error("flux");
  if(flux[0]===1&&s.some((v,i)=>(v===2)!==(s[(i+1)%m]===0)))throw Error("domino");
  n++;
 }
 if(n!==luc[m]+2)throw Error([m,n]);
 wraps+=n;
}
for(let m=3;m<=65;m++)for(let a=0;a<m;a++){
 const d=gcd(a,m);
 const A=[],B=[];
 for(let i=0;i<d-1;i++){
  if(d<m){const j=i+(i%2)*d; A.push([j,j+1]);}
  else (i%2?B:A).push([i,i+1]);
 }
 if(!matching(A)||!matching(B)||count(product(m,a,[A,B]))!==1)throw Error([m,a,A,B]);
 constructions++;
}
console.log({wraps,constructions});
~~~

- The [March Cayley–Delannoy generalization notebook](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) suggested looking for a short local tile alphabet rather than enumerating all cycle covers. Conservation of cut flux gives the exact alphabet here.
- The [June sorted-gap compression test](https://github.com/eliottcassidy2000/math/commit/eb5ca50cc12c2b18b10720d5f0c269a1cd18775a) suggested keeping literal adjacency in the compressed model. It is not enough to find a tree of residue cycles; its links must be placed as disjoint adjacent transpositions, which uses the two physical blocks.
- The [November marked metagraph stabilization](https://github.com/eliottcassidy2000/math/commit/e7a6f2835a91413b06f631a2ab5b9608e73062b4) suggested preserving labels while changing representatives. Rotating a local matching is valid, but it is the conjugated matching that acts on the chosen return fiber.
- The [rotation-lattice torus-knot archive](https://github.com/eliottcassidy2000/math/commit/228fa8278e3997e7e8dfe2d1b2709e57a691b43c) suggested separating the integer winding determined by cut flux from the final rotation residue \(a\bmod m\); the latter, not the winding by itself, determines the merge cost.

Next: with arbitrary edge voltages, characterize when minimal spanning-tree domino choices can change the marked return, or use the flux-discontinuity rule to classify Hamilton-path endpoints for these three steps.
