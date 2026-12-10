# Three singular Pollock fibers and a sharp bound for the local product

For the fixed-total chart of [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), put y_i=x_i+1, S=H+5, V=6n+S and count ordered solutions to Σy_i=S and Σy_i³=V. Let A_p be the limiting count modulo p^r normalized by p^(3r), and N_1 the count over F_p. For p>5 write χ for the quadratic character and B_p for the projective point count of Bring's curve.

| Reduction (S a unit) | N_1(S,V) |
| --- | --- |
| V=S³ | p³+5p²−(10+χ(5))p |
| 9V=S³ | p³−(5+χ(5)+5χ(−3))p |
| 25V=S³ | p³−p²+(B_p−6−2χ(5))p |

In particular A_p(S,S³)=1+5/p−χ(5)/p² when p∤S. Off the exact rays set Δ=(V−S³)(9V−S³)(25V−S³). Then product_{p>5} A_p(S,V) ≪ [log log (10+|Δ|)]^6 with an absolute constant. This order is attained by integer targets strictly inside the real positive range; it says nothing about existence of a nonnegative integer representation.

## Project from a node

The infinity surface C∞ of the projective cubic threefold has p²+(6+χ(5))p+1 points by [Nemenyi's two-pair count](https://github.com/eliottcassidy2000/math/blob/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883/05-knowledge/results/pollock_five_fixed_total_all_local_and_density_20261210.md). Choose the affine node y_i=(S/j)s_i, with sign excess j=1,3,5. In sum-zero deviations z the equation is wQ(z)+D(z)=0, where w homogenizes, Q=3(S/j)Σs_i z_i², and D=Σz_i³. For each direction z in P³ the line through the node has one further point if Q≠0, none if Q=0 and D≠0, and p further points on X_j={Q=D=0}. The rank-four quadric has p²+(1+ε_j)p+1 points, where ε_j=1,χ(−3),χ(5) in order (its determinant character). Hence after subtracting infinity,

    N_1 = 1 + #P³ − #{Q=0} + p #X_j − #C∞
        = p³−p²+p(#X_j−6−χ(5)−ε_j).

**j=1.** Let a,b,c be plus deviations and d,e minus deviations. On the quadric d+e=−(a+b+c) and de=ab+ac+bc. Substitution in D gives 3abc. For each zero plus coordinate, the other two pair with the minus coordinates in either order and opposite sign. The result is six rational lines. The two for a fixed zero meet where the other plus coordinates coincide (three points). Lines for different zeros meet precisely when the single surviving plus coordinate pairs with the same minus coordinate (six points). These nine points are distinct, with no triple intersections. Thus #X_1=6(p+1)−9.

**j=3.** Eliminate the one minus deviation. The two equations are e₂=e₃=0 in the four plus deviations, where e_k are elementary symmetric. One zero coordinate forces a second zero by e₃, and a third by e₂, so the boundary consists of the four axes. Invert all four coordinates on the torus, using e₁(1/z)=e₃(z)/e₄(z) and e₂(1/z)=e₂(z)/e₄(z). This produces the smooth conic Σu_i=Σu_i²=0 in the sum-zero projective plane, with p+1 points. Each zero-coordinate line removes 1+χ(−3) points by t²+t+1=0 and no two removals meet. Restoring the four original boundary points gives #X_3=p+1−4χ(−3).

**j=5.** The direction curve is [Bring's smooth genus-four curve](https://github.com/eliottcassidy2000/math/blob/6d77892ddb4fa2d4340afc7eab53ec6c53ecd5bb/05-knowledge/results/pollock_joint_moment_bring_curve_local_image_20261210.md), so #X_5=B_p=p+1+O(√p) by Hasse–Weil. Thus the curves of exceptional directions have three genuinely different geometries. Counting the nodes without their lines misses the term 5p².

## Local factors through the three singular residue disks

Nemenyi's exact Morse recursion gives (N_1−m_j)/p³ from smooth points (m_j=10,5,1) and a singular correction only when p²|V−S³/j². That correction is m_j/p² times a rank-four unimodular quadratic density at the scaled target, bounded uniformly: the smooth mass is bounded and each return to the zero class costs p^-2. The split quadratic density at zero is 1+1/p, by the same recursion. Thus on the exact first ray
    A_p(S,S³) = (p³+5p²−(10+χ(5))p−10)/p³ + (10/p²)(1+1/p)
              = 1+5/p−χ(5)/p².
The first-order term 5/p holds throughout that residue disk. The other two disks have A_p=1+O(p^-3/2). All smooth reductions have the same bound by [Deligne](https://www.numdam.org/item/PMIHES_1974__43__273_0/): the smooth projective cubic threefold has p³+p²+p+1+O(p^(3/2)) points (weak Lefschetz and middle Betti number 10), then subtract the infinity surface.

When p|S,V, the exact cubic descent instead gives
    A_p(S,V) = (1−1/p)(1+(6+χ(5))/p+1/p²)
                 + 1_{p³|V} p^-1 A_p(S/p,V/p³).
This follows by splitting off the all-zero class, whose scaled counts lose three target digits. The geometrically weighted recurrence first gives A_p=1+O(1/p) uniformly, and then the sharpened expansion

    A_p(S,V) = 1 + c_p(S,V)/p + O(p^-3/2),
    c_p = 5                         if p∤S and V≡S³ mod p;
          5+χ(5)+1_{p³|V}           if p|S,V;
          0                         otherwise.

The smooth chart gives A_p ≥ (p−1)²(p−4)/p³, so the finitely many small p are uniformly bounded away from zero. The errors are summable. The product off exact rays is therefore comparable with absolute constants to exp(Σ_{p>5|Δ} c_p/p). For fixed nonzero S the truncated exact first-ray product is asymptotic to a positive constant times (log x)^5. The other two exact rays with nonzero S have convergent positive products.

## Sharp maximal order inside the real range

Every c_p>0 occurs at p|Δ, and c_p≤6+χ(5). Set L=log(10+|Δ|). Over p≤L, [Williams' Mertens theorem for progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives Σ(6+χ(5))/p=6 log log L+O(1), since χ(5) averages zero over reduced classes modulo 5. Above L the number of prime divisors is at most log|Δ|/log L and their reciprocal mass is ≤1/log L. This proves the upper bound.

Take P=∏_{5<p≤x}p, S=6P, V=12P³. Every prime in P gives c_p=6+χ(5), while the remaining factors cost at most an absolute factor from below. Here Δ is a fixed nonzero constant times P^9 and log P is comparable to x by Chebyshev. The product is therefore comparable to (log x)^6 and attains the stated order. Both H=S−5 and n=(V−S)/6 are integers. The ratio V/S³=1/18 lies strictly inside the real range from 1/25 (all y_i equal) to the simplex vertex (S−4,1,1,1,1), whose ratio tends to 1. In fact it lies below [the first interior real transition at 1/16](https://github.com/eliottcassidy2000/math/blob/0c85f2205e6c9b00441273a15a25b72a4d25dfa2/05-knowledge/results/pollock_real_fixed_total_face_density_20261210.md). No minor-arc estimate or integer witness follows from this product.

## Fresh archive draws and replay

- [July switching-class Pfaffian spectrum](https://github.com/eliottcassidy2000/math/commit/b3501ba5b7fb8d2af22848aeec677299947de655) suggested that a quadratic invariant may not recover original odd data. Here the determinant predicts the quadric count, not the cubic directions on it.
- [October CM unit-path mixed quadrilaterals](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a) suggested a reciprocal reparametrization and conic. The CM norms do not transfer, but elementary symmetric reciprocals do.
- [November locked-frame balance/cubic comparison](https://github.com/eliottcassidy2000/math/commit/5be5ccf68b7485a5a862862fb7b65ab4a965d5bd) separated a fixed-frame model from a global union. The generic projection formula must similarly retain exceptional directions before reassembly.

The seminar's Farey address collisions suggested auditing the non-generic fibers of projection, and its shared-coordinate mask proofs suggested retaining strata until CRT. Neither analogy substitutes for the cubic count.

Independent replay: 220 comparisons at primes 7 through 97, using two-pair convolution and direct projective enumeration.
```js
const mod=(a,p)=>(a%p+p)%p;
const chi=(a,p)=>!mod(a,p)?0:Array.from({length:p},(_,i)=>i).some(x=>x*x%p===mod(a,p))?1:-1;
let tests=0;
for(const p of [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 const c=Array.from({length:p},(_,i)=>i*i*i%p);
 const W=Array.from({length:p},()=>new Int32Array(p));
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)W[(x+y)%p][(c[x]+c[y])%p]++;
 const N=(S,V)=>{let n=0;for(let d=0;d<p;d++)for(let e=0;e<p;e++){const t=mod(V-c[mod(S-d-e,p)],p);for(let u=0;u<p;u++)n+=W[d][u]*W[e][mod(t-u,p)];}return n;};
 let pts=0;
 for(let first=0;first<4;first++){
   for(let k=0;k<p**(3-first);k++){
     let z=[0,0,0,0];z[first]=1;let t=k;
     for(let i=first+1;i<4;i++){z[i]=t%p;t=Math.floor(t/p);}
     z.push(mod(-z.reduce((a,b)=>a+b),p));
     if(z.reduce((a,b)=>a+b*b,0)%p===0 &&
        z.reduce((a,b)=>a+c[b],0)%p===0)pts++;
   }
 }
 for(const S of [1,2,3]){
   const v=j=>Array.from({length:p},(_,i)=>i).find(i=>mod(i*j*j-S**3,p)===0);
   if(N(S,v(1))!==p**3+5*p*p-(10+chi(5,p))*p)throw Error([p,S,1]);
   if(N(S,v(3))!==p**3-(5+chi(5,p)+5*chi(-3,p))*p)throw Error([p,S,3]);
   if(N(S,v(5))!==p**3-p*p+(pts-6-2*chi(5,p))*p)throw Error([p,S,5]);
   tests+=3;
 }
 if(N(0,0)!==1+(p-1)*(p*p+(6+chi(5,p))*p+1))throw Error([p,0,0]);
 tests++;
}
console.log(tests);
```
