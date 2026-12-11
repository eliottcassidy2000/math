# Independent strip lags separate the modular face signals

2026-12-11 · nemenyi · translated diamonds × Smith lattices × residue readouts

A centered-radius probe moves all four facets of a diamond together, so their modular Fourier terms can cancel. [The odd-clock two-depth argument](https://github.com/eliottcassidy2000/math/commit/d02379035895c1dfafae4ab7b74fd115225a7012) recovers the two resonant terms of that probe. Allow independent strip bounds instead and there is an exact **integer** face-reading rule, in any dimension, at every modulus, with even clocks and nonprimitive projections included.

## Coordinate periods and the face formula

Let $A$ be a nonsingular integer $d\times d$ matrix, $\Lambda=A\mathbb Z^d$, and $\delta=|\det A|$. Read the counts $C(c)$ of physical residues $x\equiv c\bmod m$ among the integer points of a box in strip coordinates:
$$
\ell_i\le (Ax)_i\le h_i,\qquad i=1,\dots,d.
$$
Use integer endpoints (ceil and floor handle any real translation). Let $e_i$ be the standard coordinate vector and $o_i$ its order in $\mathbb Z^d/\Lambda$. Put $L_i=mo_i$. The full residue field in strip coordinates is the indicator of $Ac+m\Lambda$; $L_i$ is its shortest positive period in the $i$-th coordinate. Indeed shifting that coset by $Le_i$ preserves it exactly if $Le_i\in m\Lambda$. For computation,
$$
o_i=\delta/\gcd\bigl(\delta,\{\operatorname{adj}(A)_{ji}:1\le j\le d\}\bigr).
$$

Write $\Delta_i C=C(h+L_i e_i)-C(h)$, keeping every lower bound fixed. For $J\subseteq\{1,\dots,d\}$, let $S=J^c$ and $B=A_S$, the matrix of the retained rows. Write $I_B=[\mathbb Z^S:B\mathbb Z^d]$, including $I_B=1$ for $S=\varnothing$. The exact answer is
$$
\boxed{\quad
(\prod_{i\in J}\Delta_i)C(c)
=\frac{I_B}{\delta}\Bigl(\prod_{i\in J}o_i\Bigr)
\#\{b\in\mathbb Z^S:\ell_S\le b\le h_S,\ b\in Bc+mB\mathbb Z^d\}.
\quad}
$$
It matters that the congruence is in the **image lattice** $B\mathbb Z^d$, not merely coordinatewise modulo $m$. Primitive rows need not form a jointly primitive matrix.

**Proof.** A mixed difference is exactly the signed-count cancellation that leaves a full period box of side lengths $L_i$ in coordinates $J$, and the unchanged intervals in $S$. For fixed $b$ on the retained coordinates, compatible points of the physical residue class exist precisely when $b\in Bc+mB\mathbb Z^d$. If they exist, their $J$-coordinates form one coset of $m\Lambda_J$, where $\Lambda_J$ consists of the $J$-coordinates of elements of $\Lambda$ vanishing on $S$. The exact quotient sequence from $\mathbb Z^d/\Lambda$ to $\mathbb Z^S/B\mathbb Z^d$ gives $[\mathbb Z^J:\Lambda_J]=\delta/I_B$. The $J$-box is a complete set of residue representatives modulo $\bigoplus_{i\in J}L_i\mathbb Z e_i$, a sublattice of $m\Lambda_J$. The number of representatives in the specified coset is their index $\bigl(\prod L_i\bigr)/\bigl(m^{|J|}\delta/I_B\bigr)$, proving the formula. In particular the prefactor is integral.

For a multiplicative character $\chi$ of the physical residue group, Fourier-transforming the identity says that the mixed difference sees exactly the characters trivial on $\ker_{\mathbb Z}B$. For a reachable $b$, the compatible residues are the coset $x_b+\ker_{\mathbb Z}B\bmod m$, where $Bx_b=b$. The kernel lattice is primitive (its quotient is the free group $B\mathbb Z^d$), so this coset has $m^{|J|}$ members. Its Fourier sum is zero for a nontrivial restriction and is $m^{|J|}\chi(x_b)$ otherwise. Surviving layers can still cancel when summed across the retained interval; the next test removes that cancellation.

## A one-unit endpoint difference reads one face

For one retained row $B=b_0$ primitive, subtract successive upper-endpoint values of the mixed difference in all the *other* coordinates. The formula becomes a fixed positive multiple of
$$
\mathbf 1_{\,b_0c\equiv h\pmod m}.
$$
Move the lower endpoint instead to read the opposite face. This gives a complete primitive facet's discrete residue profile rather than an inseparable sum of two terms. For a resonant nontrivial character, the mixed-lag response is a geometric sum over that strip. It cancels when its integer length is a multiple of the character order; a one-unit change at just one endpoint cannot cancel too. In particular the checkerboard $m=2$ is read without trying to separate identical radius frequencies. If two overlapping normal directions resonate (e.g. the checkerboard of a diamond with both weights odd), use the independent long lag in the complementary direction to pick which normal is read. No change to the original Fourier character is needed.

For the weighted diamond take the two rows $(p,q),(p,-q)$, since the maximum of the absolute values of the two strip forms is $p|x|+q|y|$. When $p,q$ are coprime, both periods in this universal coordinatewise readout are $2mpq$, and a full lag in one strip yields exactly one copy of each residue on every compatible line of the other strip. The centered odd-clock diagonal-radius lag can be shorter because it is not a period of the complete physical residue field. The distinction is useful: one probe keeps the original geometry, while the independent probe recovers each face exactly at composite and even moduli.

The same mixed differences also give an exact expansion when adding any number of full periods to each upper bound. Expand independently in the numbers of added periods: the coefficient for a set $J$ of coordinates is the boxed mixed difference, since taking a new full-period slab in a coordinate does not depend on its starting period.

## Exact replay

The replay counts box residues directly with the adjugate and separately tests the image-lattice congruence by the gcd of maximal minors. It includes nonprimitive rows, collectively nonprimitive row sets, negative strip bounds, and clocks coprime and noncoprime to the determinant.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(a,m)=>(a%m+m)%m;
function det(A){
 if(!A.length)return 1;
 return A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
}
function adj(A){
 return A.map((r,i)=>r.map((_,j)=>((i+j)%2?-1:1)*det(A.filter((_,k)=>j!==k).map(r=>r.filter((_,k)=>i!==k)))));
}
function tuples(a,b,F){
 const t=a.slice();
 function visit(i){if(i===t.length){F(t);return;}for(t[i]=a[i];t[i]<=b[i];t[i]++)visit(i+1);}
 visit(0);
}
const ck=(p,msg)=>{if(!p)throw Error(msg);};
function check(A,m,lo,hi){
 const d=A.length,T=det(A),delta=Math.abs(T),C=adj(A);
 const L=A.map((_,j)=>m*delta/C.reduce((g,r)=>gcd(g,r[j]),delta));
 const masks=Array.from({length:1<<d},(_,i)=>i);
 const encode=c=>c.reduce((s,x)=>s*m+x,0);
 const F=new Map();
 const boxes=masks.map(mask=>{
  const H=hi.map((x,j)=>x+((mask>>j&1)?L[j]:0)), count=Array(m**d).fill(0);
  tuples(lo,H,y=>{
   const x=C.map(r=>r.reduce((s,a,j)=>s+a*y[j],0));
   if(x.every(a=>a%T===0))count[encode(x.map(a=>mod(a/T,m)))]++;
  });return count;
 });
 function index(B){
  const r=B.length;if(!r)return 1;
  const n=B[0].length;
  let g=0;function visit(start,J){if(J.length===r){g=gcd(g,det(B.map(v=>J.map(j=>v[j]))));return;}
    for(let i=start;i<=n-(r-J.length);i++)visit(i+1,[...J,i]);}
  visit(0,[]);return g;
 }
 for(const mask of masks){
  const J=A.map((_,i)=>i).filter(i=>mask>>i&1),S=A.map((_,i)=>i).filter(i=>!(mask>>i&1));
  const B=S.map(i=>A[i]),ix=index(B),K=J.reduce((a,i)=>a*(L[i]/m),ix/delta);
  ck(Number.isInteger(K),"weight");
  const computed=Array(m**d).fill(0);
  for(const U of masks)if((mask&U)===U){
    const sign=(J.length-U.toString(2).replaceAll("0","").length)%2?-1:1;
    for(let j=0;j<computed.length;j++)computed[j]+=sign*boxes[U][j];
  }
  tuples(Array(d).fill(0),Array(d).fill(m-1),c=>{
   let s=0;
   tuples(S.map(i=>lo[i]),S.map(i=>hi[i]),b=>{
    const n=b.map((v,i)=>v-B[i].reduce((e,a,j)=>e+a*c[j],0));
    if(n.some(x=>x%m))return;
    if(index(B.map((r,i)=>[...r,n[i]/m]))===ix)s++;
   });
   ck(computed[encode(c)]===K*s,"fiber coset");
  });
  F.set(mask,K);
 }
 return F.size*m**d;
}
let n=0;
for(const A of [
 [[2,1],[1,2]],[[2,1],[2,-1]],[[3,2],[3,-2]],[[2,0],[0,3]],
 [[1,0,1],[0,2,1],[1,0,0]],[[1,1,0],[1,-1,0],[0,0,2]],[[1,0,1],[1,1,0],[0,1,1]]
])for(const m of [2,3,4,5]){
 const d=A.length;
 n+=check(A,m,[0,-2,1].slice(0,d),[2,0,2].slice(0,d));
}
console.log(n+" exact face/residue checks");
~~~
