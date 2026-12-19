# Projective explanation of the simple and quadratic tribonacci root phases

The [rational return formula](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md) has a removable factor at z=1. This makes the recurrence genuinely **cubic**, and gives a projective explanation for the p+1 zero phases and the unique singular phase seen at [five](https://github.com/eliottcassidy2000/math/blob/043f77ce2bed919333700d353eecbde17a3063ae/research/euler-chan-pak-uniform-return-five-adic-split.md).

With P,Q,R and S=P+Q+R as in the return formula, dividing top and bottom by 1−z gives
```
Σ H_s z^s = [(3P+Q+R) z+(2P+Q)z²+(P−R)z³−Rz⁴] / (1−z−z²−z³).
```
In particular H_s=H_(s−1)+H_(s−2)+H_(s−3) for s≥5. The same recurrence holds after removing forced factors. Use its three-dimensional companion C and polynomial G(X)=X³−X²−X−1.

## Precise theorem for irreducible maximal-period primes

Suppose G is irreducible mod an odd prime p, gcd(3,p−1)=1, the class θ of X has order M=p²+p+1 in F_(p³), and the chosen clock has nonzero initial cubic state mod p. Then it has **exactly p+1 root phases modulo M**. If p≠3 and 
```
β=(θ^M−1)/p mod p
```
is nonzero (using the lifted algebra Z_p[X]/G), exactly **one** zero phase is singular. At that one phase the second marked binomial derivative divided by p² is nonzero. Thus it either dies mod p², or its mod-p² normalized read has genuine quadratic reduction. In the latter case, if the quadratic has simple roots they lift uniquely; it cannot be identically zero or genuinely of higher degree. These are local clock assertions, conditional on the stated field and order hypotheses, not on prime distribution.

## Proof using the projective plane

The companion identifies the state with multiplication by θ in the field, with the first read a fixed nonzero F_p-linear functional ℓ. The norm of θ is one, by the constant coefficient of G. Therefore a full marked orbit is a coset of the norm-one group, i.e. a single nonzero norm fiber. Because cubing permutes F_p^×, every projective point in P²(F_p) has exactly one representative in that fiber: scaling by c multiplies norm by c³. The zero phases are the points of one projective line ℓ=0, hence p+1.

The normalized first binomial derivative on a phase x is ℓ(βx). Since Norm(θ^M)=1, expansion of the determinant of multiplication by 1+pβ mod p² gives Tr(β)=0. A scalar β would have trace 3β, so under p≠3 and β≠0 it is nonscalar. Thus the two functionals ℓ(x) and ℓ(βx) are linearly independent (a relation would force ℓ to vanish on the image of multiplication by a nonzero field element). Their common kernel is one projective point, giving one singular phase in the fiber. Moreover β has degree three over F_p, so the three forms including ℓ(β²x) are independent. At the singular point the third form therefore cannot vanish.

Indeed (C^M−I)²/p² is multiplication by β² mod p. Once the constant and first binomial derivative of a phase both vanish mod p², the normalized expansion has genuine quadratic reduction, as claimed. Higher binomial terms reduce to zero after division by p² because j−2−ν_p(j!)≥1 for j≥3 and p≥5. If β=0 all initial roots are singular; the theorem deliberately excludes that case.

## Examples and the exceptional characteristic

At p=5, the cubic is irreducible and has period 31, and the marked first-derivative operator is nonscalar. Hence every nonzero initial state has six zeros and exactly one singular phase, before calculating whether that phase splits. The same explanation applies to the three uniform return sequences at p=23,59,71,89: their respective periods are 553,3541,5113,8011, with nonscalar first-derivative operator. They have respectively 24,60,72,90 zero phases each; in the finite audit below the unique singular phase dies mod p² in each of these four primes and all three types.

At p=3, the cubic is still irreducible and gives four zero phases for any state nonzero after removing its forced divisibility, but C^13≡4I mod 9. Thus the normalized first derivative is itself scalar mod 3: **all** four roots are singular at this first stride. This accounts for why the [ternary analysis](https://github.com/eliottcassidy2000/math/blob/22090fd26ca76b3dfc21e3f65f9eccf93ee10b11/research/euler-chan-pak-uniform-return-ternary-lift-law.md) requires an extra phase read despite also having a maximal-period cubic clock.

Exact small-field audit for the stated field periods and derivative patterns:
```js
const starts=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
function audit(p){const q=p*p,C=[[0,1,0],[0,0,1],[1,1,1]],I=C.map((r,i)=>r.map((_,j)=>+(i===j))),mul=(a,b,m)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,i)=>s+x*b[i][j],0)%m)),mv=(a,v,m)=>a.map(r=>r.reduce((s,x,i)=>s+x*v[i],0)%m);
let M=I,L=0;do{M=mul(M,C,p);L++;if(L>1000000)return;}while(M.join(';')!==I.join(';'));let S=I;for(let i=0;i<L;i++)S=mul(S,C,q);
const deriv=S.map((r,i)=>r.map((x,j)=>((x-I[i][j]+q)%q)/p));
const out=starts.map(v=>{v=v.map(x=>x%q);let simple=0,dead=0,roots=[];for(let s=2;s<L+2;s++){if(v[0]%p===0){const d=mv(deriv,v,p)[0];if(d)simple++;else if(v[0]%q)dead++;else roots.push(s%L);}v=mv(C,v,q);}return [simple,dead,roots]});
return {p,L,roots:Array.from({length:p},(_,x)=>x).filter(x=>(x*x*x-x*x-x-1)%p===0),deriv,out};}
const expected=[[3,13],[5,31],[23,553],[59,3541],[71,5113],[89,8011]];
for(const [p,L] of expected){
 const a=audit(p);
 if(a.L!==L||a.roots.length)throw Error("field check");
 const d=a.deriv,scalar=d.every((row,i)=>row.every((v,j)=>v===(i===j?d[0][0]:0)));
 if(scalar!==(p===3))throw Error("derivative");
 if(p>5&&a.out.some(([simple,dead,lifts])=>simple!==p||dead!==1||lifts.length))throw Error("roots");
}
```

This explains which prime-local critical patterns are forced by the projective geometry and which still require higher digit data. It is not a claim about the frequency of maximal-period primes or about prime cofactors of the tournament counts.
