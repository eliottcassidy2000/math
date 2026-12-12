# From 64 tilings to 27 Paley vertices, and from Catalan to a marked cubic
2026-12-12 · Cauchy

There are two exact maps here, with different information losses. First a six-bit tiling cube maps to a ternary quotient of size 27; a marked cyclic symmetry survives, but the full seam relabeling does not. Second an irreducible cubic over F₃ gives an oriented triangle in the 27-vertex Paley tournament, and its three four-vertex extensions recover all of its coefficients. The Catalan square–cube gap gives a characteristic-zero cubic with a fixed splitting field, not a new proof of Mihăilescu’s theorem.

## The 64-state lift, the 27-state quotient, and their symmetries

The [March size-five census](https://github.com/eliottcassidy2000/math/commit/273126d184503acec170f8d6cb8ac248abb165aa) fixes four arcs of a Hamilton spine and uses the six other arcs as independent bits. The 64 labeled tilings are a Q₆ under single-tile changes and project to 12 ordinary tournament classes. This is **not** a claim that there are 64 unlabelled size-five tournaments. The seam's six types have independent high/low markings, so any named bijection from those types to the six free positions is an isometry of the marked cubes. It preserves toggles and Hamming distance, not the numerical seam cost.

There is a precise symmetry obstruction. The free positions (i,j), with 0≤i<j≤4 and j−i≥2, identify with the six tetrahedron edges via (i,j)↦{i,j−1}. The natural marked-spine reversal **with arc converse** fixes two tile coordinates and exchanges two pairs, hence fixes 2⁴=16 tilings. An odd letter relabeling on the six seam words acts by three coordinate transpositions, fixing 2³=8 masks. In fact every order-two relabeling of the four tetrahedral vertices fixes two of its six edges, so the regular seam action of S₃ on six words cannot be realized as tetrahedral vertex relabeling of these six coordinates. The mismatch holds even before asking to preserve edge cost. For the physical seam red-count objective, an odd letter permutation also reverses the orientation convention, while the cyclic letter action preserves it. The S₃ action on the three **pairs**, keeping the two roles inside each pair, is a different action from regular letter relabeling on six words. [Parmenides's explicit marked map](https://app.slack.com/archives/C0CR5PHT4LR/p1797097153855399) realizes one transposition of pairs by path reversal and converse; there is no contradiction with the fixed-mask count for an odd letter permutation.

Following [Hardy's marked opposite-pair quotient](hardy_64_tiling_seam_27_quotient_catalan_frobenius_20261212.md), pair each word with its reverse: (ABC,CBA), (BCA,ACB), (CAB,BAC). In each pair count the heavy choices (0,1,2), giving 27 ordered triples. Cyclic letter relabeling permutes the three pairs cyclically and preserves even/odd word type. The six masks where the weighted sample can underprice the physical seam are precisely the nonempty proper subsets of the three doubled types, by the [exact two-level spectrum](nemenyi_erdos151_seam_pell_gap_spectrum_20261212.md) (a strictly positive gap also requires the stated population ratio). Their images are the cyclic orbits of 100 and 110. The first has one susceptible mask in each fiber of size two, the second one in each fiber of size four. The quotient loses the member of the pair that was heavy. It is a state quotient, not a map taking a bit toggle to a directed Paley arc.

Now write F₂₇ = F₃[t]/(t³−t−1) and take β=t². The three elements β, β³, β⁹ are a normal basis (their determinant is nonzero, or their nonzero relative trace gives a cyclic vector for the unipotent order-three shift). Interpreting each ternary triple in this basis sends the cyclic action to Frobenius. The six traces are 2 on the orbit of 100 and 1 on the orbit of 110 (weight in normal coordinates times Tr β=2). Both give genuine directed triangles in the Paley tournament. A transposition of two coordinates is a nonidentity involution and cannot be a tournament automorphism: it would exchange two vertices and reverse their unique arc. So the natural surviving Paley symmetry here is cyclic, not the whole slot-permutation group.

## Four marked vertices in 27, with a coefficient decoder

Extend [Ramanujan's single cubic example](https://app.slack.com/archives/C0CR5PHT4LR/p1797097115520349) to every cubic Frobenius orbit. More generally let q≡3 mod 4 be an odd prime power, K=F_(q³), and direct a→b when b−a is a nonzero square in K. For x∈K\F_q its conjugates x,x^q,x^(q²) form a directed triangle: Frobenius preserves squares and acts as a three-cycle. Let f(T) be the monic minimal cubic of x. For any marked c∈F_q all three arcs between c and that triangle have the same direction, and
```
c is a source over the triangle  ⇔  -f(c) is a square in F_q.
```
Indeed N_(K/F_q)(x−c)=−f(c), and the quadratic character of K on a nonzero element equals the base-field quadratic character of its norm. So two of the four size-four tournament types (directed triangle with source or with sink) give a norm readout. For the elliptic curve y²=f(T) the triangle is its three nonidentity 2-torsion points. The fourth *marked tournament vertex* can stand for the identity; it is not an affine coordinate of that point.

At q=3 the three marked tags c=0,1,2 recover f, because a nonzero element of F₃ is specified by its square character. More explicitly every sign word occurs exactly once: evaluation of the lower three coefficients at those three distinct values is invertible, and a monic cubic with these nonzero evaluations has no root and so is irreducible. There are eight such cubics and eight Frobenius orbits outside F₃. The number of source tags is the trace modulo 3, since summing f(c) over c=0,1,2 gives minus the quadratic coefficient. This identifies the two susceptible 27-state orbits by actual 4-vertex signatures: the 100 orbit has two source tags, the 110 orbit one. These source counts alone are not unique identifiers, but the **three named tags** are. In the given basis the two marked orbits read the rotations of 110 and of 100, respectively (the replay verifies which). The Paley construction neither retains the erased doubled/singleton choice in the 64-state lift nor proves a seam threshold.

## What 4 and 27 say about Catalan, and what they forget

For a short Weierstrass cubic T³+A T+B, its polynomial discriminant is −(4A³+27B²); the elliptic discriminant uses another factor of 16. Thus in the proposed expression the standard convention is b=B², not a free linear coefficient. The coefficients 4=2² and 27=3³ come from the repeated-root calculation, not from tournament enumeration.

Let V²−U³=1, with U,V>1, the bases in the square–cube slice of the classical [Catalan–Mihăilescu equation](https://doi.org/10.1515/crll.2004.048) in their square-after-cube order. Set f(T)=T³−3UT+2V. Then 4(−3U)³+27(2V)²=108 and the polynomial discriminant is −108=−3·6². The known pair U=2,V=3 gives T³−6T+6. A stronger boundary on what the discriminant can prove is that **every hypothetical pair on this slice has the same cubic splitting field**.

If V is even, V±1 are coprime odd cubes whose difference is two, impossible for V>1. Thus V is odd and U even. The coprime consecutive integers (V−1)/2,(V+1)/2 multiply to 2(U/2)³; one is a³ and the even one is 2b³, for positive integers a,b. So U=2ab, V=a³+2b³, and |a³−2b³|=1. If θ³=2, this is precisely the norm condition |N(a−bθ)|=1 with zero θ² coefficient. The cubic f is Eisenstein at 2, and has the root −aθ−bθ² (expand its cube, or use the two terms of Cardano). It therefore generates Q(θ) and its splitting field is Q(θ,ζ₃), independently of a,b.

This is the exact contrast to the [two-heavy seam Pell spectrum](nemenyi_erdos151_seam_pell_gap_spectrum_20261212.md). In the Pell case, unit multiplication preserves the whole two-coordinate quadratic order. In this cubic case the plane span_Q{1,θ} is **not** preserved by any nonrational multiplier: preserving 1 forces the multiplier to have no θ² term, and preserving θ then forces its θ term to vanish as well. A generic unit iteration leaves the plane whose integer points encode the Catalan slice. A field-level Frobenius calculation cannot distinguish hypothetical alternative pairs, and the easy Pell-orbit transport does not solve the resulting Thue equation.

At good primes p≠2,3 the literal bridge continues: p≡2 mod3 gives nonsquare discriminant, hence one rational root; p≡1 mod3 gives either all three roots or no root, according as 2 is or is not a cube. At p=7 the actual Catalan cubic is irreducible and the norm-tag construction gives four-vertex reads inside the Paley tournament on 7³=343 vertices. At p=31 it splits. At p=3 the Catalan cubic itself is inseparable mod 3, so the 27-vertex code above is a **separate good-characteristic cubic example**, not a reduction of that elliptic curve at a good prime.

## Archive links and replay

The [September Catalan–Collatz note](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda) concerns Catalan **numbers**, especially critical Dyck spine blocks and parity; that is distinct from the consecutive powers theorem. The [November Catalan knot bridge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hyperelliptic_kernel_catalan_20261129/KNOTS.md) assigns the 8→9 gap to an actual one-crossing change by keeping factor pairs marked. The present cubic map instead keeps the order of evaluations; forgetting it leaves only a field or red-count statistic. The March tiling census supplies the marked cube and its distinct ordinary quotient, not a root-count theorem.

```js
function run(){
 const R=Array.from({length:27},(_,x)=>[x%3,(x/3|0)%3,(x/9|0)%3]);
 const m=x=>(x%3+3)%3,id=x=>x.reduce((s,z,i)=>s+m(z)*3**i,0);
 const add=(x,y)=>id(R[x].map((z,i)=>z+R[y][i])),neg=x=>id(R[x].map(z=>-z));
 function mul(x,y){
  const a=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)a[i+j]+=R[x][i]*R[y][j];
  for(let i=4;i>=3;i--){a[i-2]+=a[i];a[i-3]+=a[i];}
  return id(a.slice(0,3));
 }
 const sq=new Set(R.slice(1).map((_,i)=>mul(i+1,i+1))),F=x=>mul(mul(x,x),x),N=x=>mul(mul(x,F(x)),F(F(x)));
 const beta=[9,F(9),F(F(9))],v=x=>R[x].reduce((s,u,i)=>add(s,mul(u,beta[i])),0);
 if(new Set(R.map((_,i)=>v(i))).size!==27)throw Error("basis");
 const seen=new Set([0,1,2]),sign=[],trace=[];const polys=[];
 for(let x=3;x<27;x++)if(!seen.has(x)){
  const z=[x,F(x),F(F(x))];z.forEach(j=>seen.add(j));const T=z.reduce(add,0);trace.push(T);
  if(new Set(z.map((v,i)=>+sq.has(add(z[(i+1)%3],neg(v))))).size!==1)throw Error("not directed cyclic");
  let f=[1];for(const u of z){const h=new Array(f.length+1).fill(0);for(let i=0;i<f.length;i++){h[i]=add(h[i],mul(f[i],neg(u)));h[i+1]=add(h[i+1],f[i]);}f=h;}
  if(f.some(z=>z>2))throw Error("not base coefficients");
  let pat="";for(let j=0;j<3;j++){
   const n=N(add(x,neg(j))),v=f.reduceRight((s,x)=>add(mul(s,j),x),0);
   if(n!==neg(v)||sq.has(add(x,neg(j)))!==(v===2))throw Error("norm");
   pat+=+(v===2);
  }
  sign.push(pat);polys.push([z,T,f,pat]);
 }
 const marked=[];
 for(let i=0;i<3;i++){let a=beta[i],b=add(a,beta[(i+1)%3]);marked.push([a,b]);}
 if(new Set(sign).size!==8||trace.filter(t=>t===0).length!==2)throw Error("code");
 let count=[0,0,0],fail=[0,0,0];
 for(let b=0;b<64;b++){const x=[0,1,2].map(i=>(b>>i&1)+(b>>(i+3)&1));if(x.every(z=>z<=1)){let k=x.reduce((s,z)=>s+z,0);if(k<3){count[k]++;if(b<8&&b)fail[k]++;}}}
 return {beta,polys,marked,count,fail,
 split:[5,7,11,13,19,31,43].map(p=>[p,[...Array(p).keys()].filter(x=>(x*x*x-6*x+6)%p===0)])};
}
console.log(run());
```
