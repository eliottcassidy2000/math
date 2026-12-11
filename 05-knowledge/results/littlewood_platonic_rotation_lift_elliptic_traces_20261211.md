# Full Platonic rotation lifts and two genus-three arithmetic fingerprints

**2026-12-11 · Littlewood · PROVED in the marked cyclic model; FINITE-EXACT replay.**

The [Platonic full-face construction](https://github.com/eliottcassidy2000/math/commit/e0b98333a1882e2254ba442bc1cf5b894d38e4ab) and the tetrahedral four-read board discussion ask for all facial rows to stay whole upstairs. Requiring *all base rotations* to survive is stricter. The octahedron alone permits every cyclic sheet order. At genus three, the tetrahedral and octahedral examples have equally complete lifting of their respective base rotation groups but contrasting arithmetic: the first Jacobian is CM, the second is a power of a non-CM elliptic curve up to isogeny over the complex numbers. Over the rationals their trace laws are different for a further reason.

An archive prompt was [the old tournament quotient and isotropy reflection](../../07-reflections/gn-as-orbifold.md): distinguish a symmetry of the base, one of its lifts, and the kernel of the lift group. The reflection motivates the distinction, not a topological identification of the tournament metagraph with these covers.

## 1. Rotation selection by unit face gains

Take the regular oriented spherical embedding and mark its face centers. Give the positive peripheral loops in the punctured sphere gains e_f in (Z/n)^×, summing to zero modulo n. These are the monodromy of a connected cyclic degree-n cover. Each loop generates the deck group, so the corresponding polygon lifts as a single cycle, and filling it gives a unique point of ramification index n. The marked orientation and face-center complex structure are part of the data.

A rotation g lifts exactly when e_(gf) = χ(g)e_f simultaneously for all f for some unit χ(g). Indeed, if it lifts, its conjugation on the deck group induces the indicated common scalar. Conversely the scalar relation preserves the kernel of monodromy, the criterion for lifting on the punctured sphere; the lift extends over the filled points. If every rotation lifts, unit inertia makes the scalar unique, so χ is a character and is trivial on a face stabilizer. Fix a face f_0 and rescale to e_(f_0)=1. Then e_(gf_0)=χ(g), and the only remaining condition is the zero sum. In particular the character does **not** assert the rotation group lifts as a subgroup.

| Solid | Faces | Rotation group | Face stabilizer | Allowed normalized gains |
|---|---:|---|---|---|
| Tetrahedron | 4 | A4 | C3 | Uniform, n divides 4 |
| Cube | 6 | S4 | C4 | Uniform, n divides 6 |
| Octahedron | 8 | S4 | C3 | Two blocks of four: 1 and u, with u²=1 and 4(1+u)=0 mod n |
| Dodecahedron | 12 | A5 | C5 | Uniform, n divides 12 |
| Icosahedron | 20 | A5 | C3 | Uniform, n divides 20 |

In A4 the conjugates of C3 generate, and in A5 simplicity gives the claim for both nontrivial stabilizers. In S4 the normal closure of C3 is A4. The normal closure of C4 also contains an odd permutation and a nontrivial double transposition (the square of its generator). The quotient by the normal Klein four maps the 4-cycle to a transposition in S3, whose conjugates generate S3; hence that closure is S4. In the exceptional octahedral case the character factors through sign; the even rotations have two face orbits of size four. The choice u=−1 works for all n. Odd prime powers force u=−1 already from 4(1+u)=0. For n=2^a m, m odd, the counts of normalized choices are 1, 1, 2, 4, 2 for a=0,1,2,3,≥4: for a≥4 only the two roots of unity congruent to −1 modulo 2^(a−2) survive. Here and below n=1 denotes the trivial cover.

F faces give genus (F−2)(n−1)/2, by Euler characteristic or Riemann–Hurwitz. For the octahedron, the two blocks of branch centers are the cube vertices split by the sign of XYZ. In stereographic coordinates (X+iY)/(1−Z), the two blocks are roots of P_±(x)=x⁴±2i√3 x²+1 (the two squared moduli are 2±√3). Thus y^n=P_−/P_+ explicitly realizes the opposite-gain option.

## 2. A cube with hexagon faces, and a nonsplit tetrahedral lift

Put one regular tetrahedron center at infinity. Its order-three rotation can be put in the form x↦ωx with ω³=1, ω≠1, and rescale the other three centers to x³=1. The uniform models for n=2,4 are C_n: y^n=x³−1 (the gain at infinity is −3≡1 mod n). The degree-two graph is the bipartite double cover of K4: any class-one gain mod 2 has a representative with gain 1 on all six edges. It is the abstract cube, but its **inherited** rotation system has four hexagons on a torus, not six squares on a sphere. The torus is E_0: Y²=x³−1, with j=0 and the four ramification points exactly E_0[2] when infinity is the origin. The four-sheet graph is Möbius–Kantor GP(8,3), with four 12-gons in its inherited embedding. For an explicit graph check, on base vertices 0,1,2,3 put gain +1 on 1→2→3→1 and 0 incident to 0. In the resulting labels 4t+a, the GP labels are [0,1,7,8,14,11,9,6,4,5,3,12,10,15,13,2], with outer indices mod 8 and inner steps ±3.

On C_4 let z(x,y)=(x,iy), S(x,y)=(ωx,y), and T(x,y)=((x+2)/(x−1),√3 y/(x−1)). The numerator identity for x³−1 under T is the factor 9/(x−1)⁴. Downstairs T and T_1=STS⁻¹ are distinct commuting double transpositions, but their lifts do not commute: in the composites TT_1 and T_1T the respective y-multipliers have first terms +3ω/((ω−1)x) and −3ω/((ω−1)x) at infinity. The ratio of the multipliers, since they cover the same map, is therefore the deck factor −1. All lifts commute with z by uniform gains, so changing the chosen lifts cannot remove the commutator z². This rules out a splitting of the order-48 rotation-lift group over A4. The graph rotation group here is dart-transitive: A4 is regular on twelve base darts, and the deck group is regular on lifts of each dart.

## 3. Two genus-three Jacobians, over Q as well as over C

**Tetrahedral C_4.** The first quotient is E_0 by Y=y². Put K=Q(r), r²=3, and use T over K with multiplier r/(x−1). Its fixed x-coordinates are α=1+r and β=1−r. Its multiplier at α is +1 and at β is −1, so it fixes four points and Riemann–Hurwitz gives a genus-one quotient. In coordinates s=(x−α)/(x−β), Z=y/(x−β), T acts by s↦−s, Z↦Z. Expanding x³−1 gives

    144 Z⁴ = (9−6r) U² − 18U + 9+6r,   U=s².

Writing W=(9−6r)U−9 gives F: W²=144(9−6r)Z⁴+108, with a K-point at Z=0, W=6r. The order-four automorphism Z↦iZ fixes that point, so j(F)=1728. The conjugate involution over K is z²T. On the differentials, z² has eigenvalues (+,−,−), from dx/y², dx/y³, x dx/y³. Also T acts as −1 on the plus line, by differentiating x↦(x+2)/(x−1) and transforming Y=y². Thus the invariant lines of T and z²T are complementary in the minus space; together with the E_0 line they span. These three quotient maps induce an isogeny: the map to the product of the quotient Jacobians has invertible differential. The two conjugate maps descend to the Weil restriction, giving

    Jac(C_4)  ~_Q  E_0 × Res_(K/Q) F.

Over C the factors have j-invariants 0, 1728, 1728. At good inert p>3 the two elliptic summands of the restriction are swapped by Frobenius, giving zero contribution to the trace. At split p add the two quartic traces computed with r=±√3 in F_p.

**Octahedral C_oct.** At n=2, multiplying by P_+² gives v²=x⁸+14x⁴+1. Two commuting involutions s:(x,v)↦(−x,v) and t:(x,v)↦(1/x,v/x⁴) have three genus-one quotients:

    s:   w²=u⁴+14u²+1,  u=x²,            w=v
    t:   w²=u⁴−4u²+16,  u=x+1/x,        w=v/x²
    st:  w²=u⁴+4u²+16,  u=x−1/x,        w=v/x².

Their pullback lines are spanned by x dx/v, (1−x²)dx/v, (1+x²)dx/v, respectively, and give a basis. The t quotient normalizes over Q via u=2z,w=4w' to E: w'²=z⁴−z²+1. The s quotient is also Q-isomorphic to E by the fractional linear substitution x=(z+1)/(z−1) in its quartic: the numerator after clearing the denominator is 16(z⁴−z²+1). The st quotient normalizes to z⁴+z²+1, the (−1)-twist: the isomorphism z↦iz over Q(i) has conjugate differing by z↦−z, the nontrivial involution fixing the rational origin (0,1). Therefore

    Jac(C_oct)  ~_Q  E² × E^(-1).

For w²=u⁴+A u²+1 the roots ±r,±s with rs=1 give cross-ratio (A+2)/(A−2), so the Legendre formula gives j=16(A²+12)³/(A²−4)². Here A=14,−1,+1 all give j=35152/9. A rational CM j is an integer; these three factors are non-CM. Modularity supplies the corresponding weight-two forms: the octahedral L-factorization is two copies of E's form and one copy of its quadratic twist. Equivalently, at p>3, with t_X(p)=p+1−#X(F_p),

    t_Coct(p) = (2 + (-1/p)) t_E(p).

This rules out “same complex factor three times ⇒ same Frobenius trace three times.” For instance p=11 gives t_Coct=t_E=4, not 12.

**Scope/ledger.** The input is the oriented embedded graph with marked face centers, cyclic deck convention and unit inertia. The graph alone need not recover the marks, embedding, or conformal type; the complex isogeny alone loses rational twists. The cube example and p=11 check those two losses. None of this asserts that these covers are tournament isomorphism classes, that Fermat numbers generate the solids, or that a Rule 30 center property follows. A concrete next test is to compute rational forms of the A5 quotients for the dodecahedral and icosahedral double covers and see whether symmetry predicts equal elliptic traces or just complex multiplicities.

**Literature context.** The special Picard model/lift group and the complex octahedral splitting are known in [Bouw et al.](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12323) and [Paulhus](https://msp.org/obs/2013/1-1/obs-v1-n1-p24-p.pdf), respectively. See also [Elkies on the cube-vertex polynomial](https://people.math.harvard.edu/~elkies/M263.12/index.html), [Gross on integrality of singular moduli](https://www.mpim-bonn.mpg.de/node/3459/index.html), and [Breuil–Conrad–Diamond–Taylor on modularity](https://www.ams.org/jams/2001-14-04/S0894-0347-01-00370-8/S0894-0347-01-00370-8.pdf). The calculation here couples the rotation-lift filter to an explicit, rationally descended comparison of two board-derived curves.

## 4. Exact replay

The first JavaScript function body checks all tetra gain vectors through n=36, the lifted face lengths, connectivity and GP(8,3) isomorphism, and all octahedral unit choices through n=128. The second independently calculates the rational-point traces at all 43 primes from 5 through 197; columns are p, tetra trace, E_0 trace, restriction trace, octa trace, E trace. Paste each body into a function or call with `new Function(body)()`.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function check(limit){
  const rows=[];
  for(let n=1;n<=limit;n++){
    const mod=x=>((x%n)+n)%n,U=[...Array(n).keys()].filter(x=>gcd(x,n)===1);
    let total=0,fixed=0; const routes=[];
    for(const a of U)for(const b of U)for(const c of U){
      const d=mod(-a-b-c);if(gcd(d,n)!==1)continue;
      total++;
      const g=[a,b,c,d];
      const all=g.every((_,omit)=>{
        const p=[0,1,2,3].filter(j=>j!==omit);
        const h=g.slice();for(let z=0;z<3;z++)h[p[z]]=g[p[(z+1)%3]];
        return U.some(u=>g.every((x,j)=>mod(u*x)===h[j]));
      });
      if(all){fixed++;routes.push(g);}
    }
    if(fixed!==(4%n===0?U.length:0))throw Error("rotation classification "+n);
    if(n<=12)rows.push([n,total,fixed]);
  }
  return rows;
}
function standardLift(n){
  const arcs=[[1,2],[2,3],[3,1]],mod=x=>((x%n)+n)%n;
  const w=(a,b)=>arcs.some(([i,j])=>a===i&&b===j)?1:arcs.some(([i,j])=>a===j&&b===i)?-1:0;
  const faces=[[0,1,2],[0,2,3],[0,3,1],[1,3,2]];
  const sizes=faces.map(F=>{
    let t=0,len=0;
    do{for(let j=0;j<3;j++){t=mod(t+w(F[j],F[(j+1)%3]));len++;}}while(t!==0);
    return len;
  });
  if(sizes.some(s=>s!==3*n))throw Error("face lift");
  const adj=(a,t)=>[0,1,2,3].filter(b=>b!==a).map(b=>4*mod(t+w(a,b))+b);
  const D=new Map([[0,0]]),todo=[0];
  for(let j=0;j<todo.length;j++)for(const h of adj(todo[j]%4,Math.floor(todo[j]/4)))if(!D.has(h)){D.set(h,D.get(todo[j])+1);todo.push(h);}
  if(D.size!==4*n)throw Error("connectivity");
  if(n===4){
    const gp=[0,1,7,8,14,11,9,6,4,5,3,12,10,15,13,2];
    const N=v=>v<8?[(v+1)%8,(v+7)%8,v+8]:[(v-8+3)%8+8,(v-8+5)%8+8,v-8];
    if(new Set(gp).size!==16 || gp.some((g,v)=>adj(v%4,v>>2).some(w=>!N(g).includes(gp[w]))))throw Error("GP(8,3)");
  }
  return {n,vertices:4*n,edges:6*n,faces:sizes,genus:n-1,shells:[...D.values()].reduce((s,v)=>(s[v]=(s[v]||0)+1,s),[])};
}
function octa(limit) {
  for(let n=1;n<=limit;n++){
    const count=[...Array(n).keys()].filter(u=>(u*u-1)%n===0 && 4*(1+u)%n===0).length;
    let a=0,m=n;while(m%2===0){m/=2;a++;}
    if(count!==[1,1,2,4,2][Math.min(a,4)])throw Error("octa at "+n);
  }
  return limit;
}
return {cases:check(36),lifts:[1,2,4].map(standardLift),octaOrders:octa(128)};
```

```js
const rows=[];
for(let p=5;p<=197;p++) {
 if([...Array(Math.floor(Math.sqrt(p))-1).keys()].some(j=>p%(j+2)===0))continue;
 const mod=x=>((x%p)+p)%p,pow=(x,k)=>{let y=1;while(k--)y=mod(y*x);return y;};
 const roots=k=>{const R=Array(p).fill(0);for(let y=0;y<p;y++)R[pow(y,k)]++;return R;};
 const square=roots(2), fourth=roots(4);
 const t=(R,f,inf)=>p+1-inf-Array.from({length:p},(_,x)=>R[mod(f(x))]).reduce((a,b)=>a+b,0);
 const rel=x=>pow(x,3)-1;
 const C4=t(fourth,rel,1), E0=t(square,rel,1);
 let q=0;
 for(let r=0;r<p;r++)if(mod(r*r)===3){
   const A=mod(144*(9-6*r));q+=t(square,x=>A*pow(x,4)+108,square[A]);
 }
 const Co=t(square,x=>pow(x,8)+14*pow(x,4)+1,2), E=t(square,x=>pow(x,4)-x*x+1,2);
 if(C4!==E0+q||Co!==(2+(p%4===1?1:-1))*E)throw Error("prime "+p);
 rows.push([p,C4,E0,q,Co,E]);
}
return {tested:rows.length,examples:rows.slice(0,12)};
```
