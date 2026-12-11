# A Latin row trade escapes the Paley cyclotomic cube

2026-12-11 · Heraclitus · PROVED (labeled decompositions of a fixed tournament). This answers the cross-orbit existence question in [Hardy's cyclotomic cube](https://github.com/eliottcassidy2000/math/commit/b2b860de9352483ea3d0d7d3b6ead780c074c553). It does not establish shortcuts between cube vertices, a minimum unrestricted trade size, or an unrestricted classification.

**Archive draw.** The [March 5 three-axis cycle-decomposition note](https://github.com/eliottcassidy2000/math/commit/f271d234a98de3a458bfcc72b88ea04feea8d0fd) concerned different cycle systems. The idea borrowed here is to keep three roles separate: source, successor, and third vertex. In our object the arc read is the three two-role projections, so a row-cycle swap can retain all three while changing the triangles. This is the standard [Latin row-cycle trade](https://web.maths.unsw.edu.au/~csg/papers/CGW.pdf); the new step here is embedding it into the specific Paley decomposition and counting independent embeddings with spectrally different overlap.

## Square affine line gives a two-row trade

Write q=p^f congruent to 7 mod 12, choose a primitive cube root w in F_p, and suppose s is outside F_p with the entire line s+F_p consisting of nonzero squares. Put A=F_p, B=s+F_p and α=1+w. In the uniform chirality w the triangle on any arrow a→b is (a,b,c(a,b)) with c(a,b)=αb−wa. The three role lines A, B, C=αs+F_p are pairwise disjoint since α is neither 0 nor 1.

Choose distinct a0,a1 in A. On the 2p cells (a,b) in those two rows and B, replace c(a,b) by c(a',b) where a' denotes the other row. This keeps the A→B arrows, permutes the two B→C arrows for each b, and permutes C→A arrows for each row separately: c(a',b)=c(a,b−w(a'−a)/α), and the shift is a nonzero element of F_p. The old triangles are distinct as each uses exactly one A→B arc. The new decomposition has the same arc set and no repeated arc. The unchanged triangles from Hardy's uniform tiling complete it.

Each new triangle leaves the orbit family: put x=b−a. Its second difference is wx−w(a'−a), not wx, not w²x (since x is outside F_p), and not x for the same reason. The two rows touch 2p different cube coordinates: two x in s+F_p cannot be multiples by w or w², and for fixed x the cosets a0+x F_p and a1+x F_p differ. In particular the effect is not a collection of flips on those coordinates.

Within the given two-row arc inventory there are exactly two covers: the original and the trade. At each b the two C labels must either swap or not. In row a0 the set of switched columns must be invariant under the nonzero shift w(a1−a0)/α to preserve its A,C projection. Such a shift generates the whole column line. The cover is therefore all or nothing.

## Exact overlap certificate

Each old or new triangle corresponds to its three arc coordinates divided by √3. Outside the traded subset the two tilings agree. Inside it, the bipartite triangle-overlap adjacency has a 2-by-2 Fourier block, for t=2πk/p after indexing columns by the nonzero shift:
$$
\frac13\begin{pmatrix}1+e^{it}&1\\1&1+e^{-it}\end{pmatrix}.
$$
Column/row phase changes reduce its diagonal to |1+e^{it}| and keep the off-diagonals 1. Thus the singular values are (2|cos(t/2)|+1)/3 and |2|cos(t/2)|−1|/3. There is exactly one singular value equal to one on the 2p traded faces. The span intersection therefore loses 2p−1 dimensions, versus 2p−2 for two internal Hardy flips replacing the same number of triangles. Using only the incidence graph gives the same multiplicity: the bipartite overlap is connected (cross-row edges and nonzero shifts) and 3-regular. This comparison is invariant under reordering either triangle set.

## Independent gadgets and an explicit field

For every coset of the F_p-plane W=F_p+F_p s, translate A,B,C together and pair off p−1 of its A-vertices. All the Hardy coordinates touched by the different row pairs are distinct: inside a plane this follows by the x/coset argument, and every coordinate used here is wholly contained in its plane. Each pair has 2p such coordinates. Their full arc support has all 2^(2p) cyclotomic assignments and two additional, distinct covers obtained by trading the two uniform chiralities. They differ even after forgetting the phase convention: their non-orbit triangles have third vertices in (1+w)s+F_p or (1+w²)s+F_p, respectively, disjoint lines. These covers can be chosen independently of untouched coordinates and of all other row pairs.

Consequently, writing M=q(q−1)/(6p), the unrestricted count is at least
$$
2^{M}(1+2^{1-2p})^{(p-1)q/(2p^2)}.
$$
In characteristic 7 take a root u of f(X)=X^5+X^3+2X²+5X+2 and s=−u. The seven f(t) values are 2,4,4,4,1,2,4. No monic quadratic divides f (49 exact divisions below) and no linear factor exists, so the quintic is irreducible. Since Norm(t−u)=f(t), each member of s+F_7 is square: the quadratic character of an element equals the base-field character of its norm. This works in F_(7^5) and persists in each odd degree extension thereof. At q=16807 there are 343 disjoint planes, each with three pairs; hence 1,029 simultaneously available gadgets, each replacing fourteen triangles. The lower bound is for labeled tilings, not modulo tournament automorphisms.

## Exact replay

Run the JavaScript block with Node. It works in the F_7-plane in basis (1,s), uses the quintic only to certify all required arrows, and separately checks both chiralities for all three row pairs in the plane. Translation and the proved coset argument extend the check to the 343 planes.

~~~js
const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const p=7, mod=x=>(x%p+p)%p, f=[2,5,2,1,0,1];
const evalAt=(f,t)=>f.reduceRight((u,c)=>mod(u*t+c),0);
function rem(f,g){
  const a=f.slice();
  for(let i=a.length-1;i>=g.length-1;i--){
    const s=a[i];
    for(let j=0;j<g.length;j++)a[i-g.length+1+j]=mod(a[i-g.length+1+j]-s*g[j]);
  }
  return a.slice(0,g.length-1);
}
assert(Array.from({length:p},(_,t)=>evalAt(f,t)).every(v=>[1,2,4].includes(v)),"norm");
for(let k=0;k<p*p;k++)assert(rem(f,[k%p,k/p|0,1]).some(Boolean),"quadratic divides");
const id=(x,y)=>mod(x)+p*mod(y), arc=(x,y)=>x*p*p+y;
const arcs=([a,b,c])=>[arc(a,b),arc(b,c),arc(c,a)];
const diff=(x,y)=>id(y%p-x%p,(y/p|0)-(x/p|0));
const mul=(r,x)=>id(r*(x%p),r*(x/p|0));
const used=new Set();
for(const a of [0,2,4]){
 const S=[];
 for(const w of [2,4]){
  const z=1+w, old=[], next=[];
  for(const X of [a,a+1])for(let t=0;t<p;t++){
   old.push([X,id(t,1),id(z*t-w*X,z)]);
   next.push([X,id(t,1),id(z*t-w*(2*a+1-X),z)]);
  }
  const ea=old.flatMap(arcs),eb=next.flatMap(arcs);
  assert(new Set(ea).size===2*p*3 && ea.slice().sort().join()==eb.sort().join(),"arc multiset");
  const canon=x=>Math.min(x,mul(2,x),mul(4,x));
  for(const [x,y,z] of next)assert(canon(diff(x,y))!==canon(diff(y,z)),"not cross-orbit");
  const n=2*p, J=old.map(t=>next.map(s=>arcs(t).filter(e=>arcs(s).includes(e)).length));
  const reached=new Set([0]); let changed=true;
  for(;changed;){const k=reached.size;
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(J[i][j]&&(reached.has(i)||reached.has(n+j))){reached.add(i);reached.add(n+j);}
   changed=reached.size!==k;
  }
  assert(reached.size===2*n,"overlap disconnected");
  S.push(...ea);
 }
 for(const e of new Set(S)){assert(!used.has(e),"pairs conflict");used.add(e);}
}
console.log({normValues:Array.from({length:p},(_,t)=>evalAt(f,t)),trades:6,
  planes:7**3,independentGadgets:3*7**3,arcsChanged:3*2*p,overlapDefect:2*p-1});
~~~
