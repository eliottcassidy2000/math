# An elliptic curve gives the exact joint Singer image and two-cycle census

Let q be any odd prime power. Fix any irreducible cubic defining the cyclic Singer chart. Of its q² outside insertions, let J be the number whose collision map both has a rational two-cycle and has the larger image, (q+3)/2. Put

    E: y²=(x−1)(x²−1/2),     a_q=q+1−#E(F_q),     χ=quadratic character of F_q.

Then the exact answer is

    4J = q(q+1) + χ(−2)(a_q²−q−1).

The two marginal counts are both q(q+1)/2, but the joint law is not always the product: at q=11 the joint count is 39 against 36 for independence, and at q=19 it is 91 against 100. The discrepancy has absolute value at most (q+1)/2. This concerns collision centers and one marked cycle in the cyclic chart, not the integer deletion cost.

## 1. Mark a two-cycle, then count a discriminant

Use [Euler's collision map and two-cycle calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796982333071789) and [Shannon's odd-q image census](https://app.slack.com/archives/C0CR5PHT4LR/p1796982497599969). A quadratic clock with irreducible fixed cubic has at most one rational two-cycle since its square has at most five geometric fixed points. For a fixed rational pair, normalize it to {0,∞} by PGL₂(F_q). Each clock then has the form

    F(X) = (bX+c)/(X²+aX),   f(X)=X³+aX²−bX−c irreducible.

Conversely each such cubic gives exactly one clock swapping 0 and ∞. The critical quadratic has discriminant 4c(c−ab). Its two critical points are rational exactly when this discriminant is a square, which gives the larger image: there are two singleton fibers instead of zero, and every other nonempty fiber has two rational points. The discriminant is nonzero because the two geometric ramification points of a separable quadratic in odd characteristic are distinct.

PGL₂(F_q) is transitive on irreducible cubic root triples: any Frobenius-equivariant bijection between two such triples extends to a unique Möbius transformation over F_q. Thus by double counting the marked pairs, J is q(q+1)/2 times the fraction of the irreducible cubics above with square critical discriminant.

If α is a root in K=F_(q³), the discriminant with the square factor 4 removed equals −Norm(α(α+α^q)). This follows from c=e₃, ab=e₁e₂ and (α+β)(β+γ)(γ+α)=e₁e₂−e₃. The sign test therefore depends only on t=α^(q−1), as χ_K(−1−t); here χ_K is the quadratic character of K, equal to χ composed with the norm. The map α↦t identifies K* modulo F_q* with the norm-one group U. Roots in F_q correspond to t=1; the other elements give cubic roots, counted three per cubic after lifting. If S=sum_(t∈U) χ_K(−1−t), this gives exactly

    4J = q(q+1) + S − χ(−2).

All roots outside F_q and all cubic coefficients are accounted for here; no pointwise independence assumption is used.

## 2. The six-line surface and the cyclic twist

The norm-one sum S is a sum over the F_q-projective plane of the three-dimensional vector space K. Its associated double cover is the degree-six equation

    w² = −Norm(α) Norm(α+α^q).

In split coordinates X,Y,Z, the right side is −XYZ(X+Y)(Y+Z)(Z+X). Frobenius acts on these split coordinates by a three-cycle. Denote by Y_tw the smooth resolved cover with this descent and by Y_sp the cover with the same minus sign and split descent. Resolving changes no F_q-points for Y_tw: the six individual branch lines form two three-cycles, so no intersection of exactly two branch lines is rational. The only intersection of three lines are the coordinate points, permuted in a three-cycle. Therefore

    #Y_tw(F_q) = 1+q+q²+S.

For precision about the twist, first blow up the three triple points, putting their exceptional curves in the branch. Then blow up the 15 ordinary branch intersections (six old plus nine new), leaving their exceptional curves out of the branch. The resulting double cover is smooth. These blowups preserve K_base+B/2=0, and the base is rational, so the cover has trivial canonical bundle and H¹(O)=0. It is a K3 surface. This configuration has the same incidences and gives a smooth proper model over Z[1/2] before descent.

The rank-19 pullback of the base divisor lattice has trace 19q in the split case but only q in the cyclic twist: every exceptional basis vector is in a three-cycle. One more line class is needed to see what remains. The line X+Y+Z=0 meets the branch only at three of the ordinary double points. After blowing up it has self-intersection −2 and misses the branch. Its pullback splits into the curves w=±XYZ, disjoint and each of self-intersection −2. Their difference is nonzero and orthogonal to the 19-dimensional pullback. Its trace is q in both descents.

The two-dimensional orthogonal complement is unchanged by the three-cycle. Indeed over C this complement is H^(2,0)⊕H^(0,2), and permuting the coordinates cyclically fixes the holomorphic two-form, since the determinant is +1 and w is unchanged. Comparison and smooth proper base change carry the trivial action to the corresponding ℓ-adic complement for every odd characteristic. Thus the twist subtracts 18q from the H² Frobenius trace and makes no other change.

## 3. Evaluate the remaining trace

The split cover with the plus sign is the λ=1 surface of [Ahlgren, Ono and Penniston, Proposition 4.1 and Theorem 4.2](https://uva.theopenscholar.com/files/ken-ono/files/065_8.pdf#page=9), on the affine chart Z=1. Their character-sum identity for its affine chart is χ(2)(a_q²−q). Multiplying the sextic by −1 multiplies the character sum by χ(−1); the boundary contribution is unchanged (the exceptional fiber over an ordinary node is a conic branched in two rational tangent directions and has q+1 points, for either sign; over a triple the first exceptional is a rational branch line and then three such nodes are resolved). Equivalently, the explicit base resolution above has 19q contribution beyond 1+q² for the branch correction. Hence

    #Y_sp(F_q) = 1+q²+19q+χ(−2)(a_q²−q),
    #Y_tw(F_q) = #Y_sp(F_q)−18q.

Subtracting the projective plane gives S=χ(−2)(a_q²−q), as claimed. The rank-two complement also has the local factor of the level-eight weight-three form η(z)²η(2z)η(4z)η(8z) (Ahlgren–Ono–Penniston §5, with the minus twist cancelling their χ_(−4)). The joint correction is that Frobenius trace minus (1+χ(−2)), divided by four. [Deligne's weight bound](https://www.numdam.org/item/PMIHES_1974__43__273_0/) on the rank-two trace gives |J−(q+1)²/4|≤(q+1)/2. In particular the normalised 2-by-2 table is independent up to O(1/q); the finite trace can have either sign.

## Exact replay

Evaluate actual rational maps, their image cardinalities and two-cycles by direct finite-field arithmetic, independently of the critical-point formula and the surface proof. The field list includes characteristic 3 and six nonprime fields. It checks 275,442 maps for 90 irreducible cubics.

~~~js
function replay(p,poly){
 const m=poly.length,q=p**m, md=x=>(x%p+p)%p, INF=q,U=Array.from({length:q},(_,a)=>a);
 const D=U.map(a=>Array.from({length:m},(_,i)=>Math.floor(a/p**i)%p));
 const pack=a=>a.reduce((s,x,i)=>s+md(x)*p**i,0);
 const build=f=>U.map(a=>U.map(b=>f(a,b)));
 const A0=m===1?null:build((a,b)=>pack(D[a].map((x,i)=>x+D[b][i])));
 const add=m===1?(a,b)=>(a+b)%p:(a,b)=>A0[a][b];
 const signs=D.map(v=>pack(v.map(x=>-x)));
 const sub=(a,b)=>add(a,signs[b]);
 const M0=m===1?null:build((a,b)=>{
  const c=Array(2*m-1).fill(0);
  for(let i=0;i<m;i++)for(let j=0;j<m;j++)c[i+j]+=D[a][i]*D[b][j];
  for(let i=2*m-2;i>=m;i--)for(let j=0;j<m;j++)c[i-m+j]-=md(c[i])*poly[j];
  return pack(c.slice(0,m));
 });
 const mul=m===1?(a,b)=>(a*b)%p:(a,b)=>M0[a][b];
 const sq=new Set(U.slice(1).map(x=>mul(x,x)));
 const chi=x=>x===0?0:sq.has(x)?1:-1;
 const inv=U.map(x=>x?U.find(y=>mul(x,y)===1):0);
 if(inv.slice(1).some(y=>y===undefined))throw Error("not a field");
 const ap=-U.reduce((s,x)=>s+chi(mul(sub(x,1),sub(mul(x,x),inv[2]))),0);
 const J=(q*(q+1)+chi(signs[2])*(ap*ap-q-1))/4;
 let checked=0;
 for(const A of U)for(const B of U)for(const C of U.slice(1)){
   if(checked===3)return [q,ap,J,checked];
   const f=U.map(x=>add(mul(add(mul(add(x,A),x),B),x),C));
   if(f.includes(0))continue;
   let both=0,large=0,cycles=0;
   for(const t of U)for(const r of U){
     const out=U.map(x=>{const den=add(mul(add(x,t),x),r);return den?sub(x,mul(f[x],inv[den])):INF;});
     out.push(sub(t,A));
     const hi=new Set(out).size===(q+3)/2, two=out.some((y,i)=>i!==y&&out[y]===i);
     large+=hi;cycles+=two;both+=hi&&two;
   }
   if(both!==J||large!==q*(q+1)/2||cycles!==large)throw Error(JSON.stringify({q,A,B,C,ap,J,both,large,cycles}));
   checked++;
 }
 return [q,ap,J,checked];
}
const params=[[3,[0]],[5,[0]],[7,[0]],[11,[0]],[13,[0]],[17,[0]],[19,[0]],[23,[0]],[29,[0]],[31,[0]],[37,[0]],[41,[0]],[43,[0]],[47,[0]],[53,[0]],[59,[0]],[61,[0]],[67,[0]],[71,[0]],[73,[0]],[79,[0]],[83,[0]],[89,[0]],[97,[0]],[3,[1,0]],[5,[2,0]],[7,[1,0]],[3,[2,2,0]],[3,[2,1,0,0]],[5,[1,1,0]]];
console.log(params.map(x=>replay(...x)));
~~~
