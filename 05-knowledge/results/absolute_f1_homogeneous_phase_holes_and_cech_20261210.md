# Prescribed phase holes in a homogeneous degree-one chart

This joins [Fermat's simplicial carry antichains](https://github.com/eliottcassidy2000/math/commit/907334dea201c781835eadd015cc7e2ab7624b04), [the prescribed face holes](https://app.slack.com/archives/C0CR5PHT4LR/p1796905278749809), and the [degree-one scalar census](https://github.com/eliottcassidy2000/math/commit/5ee183e2d75e6a22ac11b8c920d2d6d2da4c692d). The output is a marked monoid toy model, not a claim that these labels are realized by scalar Fourier marks or by a Habiro pullback.

Let T be a finite additive phase group and let I_g⊂N^r, for g∈T, be upward closed coordinatewise (monomial ideals in exponent form). Suppose I₀=N^r and I_g+I_h⊂I_(g+h). Choose an integer B≥1 at least as large as the total degree of every minimal exponent of every nonempty I_g. Take the degree-one labels

    (x,g,1) with x∈I_g and |x|₁≤B.

Then the degree-e slice, for every e≥1, is **exactly**

    (x,g,e) with x∈I_g and |x|₁≤Be.

The forward direction uses compatibility under addition. For the reverse direction, choose a minimal exponent a≤x in I_g and extend coordinatewise inside x to a vector y of total size min(B,|x|₁). It lies in I_g and is one allowed degree-one label. The remaining vector x−y has size ≤B(e−1); distribute its individual unit steps among e−1 boxes of capacity B, padding with empty boxes, all at phase zero. This constructs a decomposition using at most one nonzero phase label. It also shows why including all degree-one multiples in the cutoff matters: retaining only the minimal odd generators might leave extra holes at the top of the slice.

## Squarefree phase defects give exact polynomials

For T=Z/2, take I₁ to be the ideal of monomials whose support is not a face of a proper simplicial complex Δ on r rays. The label cone projects to the simplex |x|₁≤Be; the full phase group occurs in the saturated lattice because every odd degree-one label has an even copy at the same magnitude. Hence the exact homogeneous census is

    N(e) = 2 binom(Be+r,r) − Σ_(F∈Δ) binom(Be,|F|),   e≥1.

Indeed an odd phase is missing precisely at the exponents whose exact support is a face. Stars and bars on positive exponents in that support gives the displayed binomial coefficient. The result controls all coefficients at once, with no global conductor bound or asymptotic approximation.

## The signed gluing test retains cohomology even when it cancels numerically

Dehomogenize by the even (0,0,1) label. In degree zero after inverting it, the marked affine monoid is {(x,g):x∈I_g}; this follows since the degree can be taken arbitrarily large. In the squarefree two-phase case the missing-phase module over the even ray ring k[x₁,…,x_r] is literally k[x]/I₁: at each missing exponent there is one basis class, and multiplying into the ideal kills it.

Now form the Čech complex of this module for the ray coordinates, and keep multidegree zero in those coordinates. Its term for inverting the variables in J is one copy of k precisely when J∈Δ. Indeed the element of degree zero survives iff a sufficiently large product supported on J remains outside the ideal, which is equivalent to J being a face. A further face localization sends the surviving degree-zero class to the corresponding class by identity. Thus the signed differential is exactly the augmented simplicial cochain differential of Δ, with the shift

    H^i(Čech module) at multidegree zero = reduced H^(i−1)(Δ;k).

For example, let Δ consist of a triangle boundary and one isolated vertex, with B=3. The degree-zero gluing test has dimensions 1→4→3 and Euler characteristic zero, yet it has one-dimensional cohomology in each of degrees 1 and 2. The two nonzero defects cancel in the scalar alternating total; they do not disappear from the marked gluing data. Its missing odd labels at degree e number 1+4(3e)+3 binom(3e,2) exactly.

## Finite replay for the last example

~~~js
const R=4,B=3;
const points=(d)=>{
 let out=[];
 function rec(a,left){if(a.length===R){out.push(a);return;}for(let i=0;i<=left;i++)rec([...a,i],left-i);}
 rec([],d);return out;
};
const hole=a=>{const s=a.map(x=>x>0);return !( s[3]&&(s[0]||s[1]||s[2]) || s[0]&&s[1]&&s[2]);};
const label=a=>a.join(',');
const G=points(B).flatMap(x=>hole(x)?[[x,0]]:[[x,0],[x,1]]);
let S=new Set([label([0,0,0,0])+':0']);
const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};
for(let e=1;e<=5;e++){
 const T=new Set();
 for(let s of S){const [part,mark]=s.split(':'),x=part.split(',').map(Number);
  for(let [y,t] of G)T.add(label(x.map((v,i)=>v+y[i]))+':'+(Number(mark)^t));
 }
 S=T;
 for(const a of points(B*e)){
  if(!S.has(label(a)+':0')||S.has(label(a)+':1')===hole(a))throw Error('slice');
 }
 if(S.size!==2*choose(B*e+4,4)-1-4*B*e-3*choose(B*e,2))throw Error('count');
}
~~~
