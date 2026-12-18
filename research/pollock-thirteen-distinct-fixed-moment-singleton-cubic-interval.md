# Thirteen distinct tetrahedra in one fixed-moment cubic interval

For every sufficiently large even H there is a single first-and-second-index-moment fiber of **13 pairwise distinct positive tetrahedral values** whose outputs contain a consecutive interval of length cH³+O(H²), at total index O(H), where c=1092/32²+364/32³. The intervals overlap as H grows. In particular all sufficiently large prescribed integers are sums of 13 distinct positive tetrahedra, 13 distinct positive octahedra, 13 distinct positive cubes, and likewise 13 distinct positive icosahedra or dodecahedra. This refines the [14-slot construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) within the fixed-moment criterion; it neither reaches Pollock's budgets nor claims the best unrestricted bounds.

## Exchange a moving pair for one marked singleton

Use centered index x, F(x)=(x³−x)/6. Put R=1092H² and m=50H+h with h a fixed bounded integer. Take one index m+12u, three reflected pairs at center m+1−u with squared magnitudes summing to η, and three reflected pairs at center m−u with squared magnitudes summing to β. Impose

    β+η=B(u)=R−78u²+6u.

These are 13 indices, with sum 13m+6 and squared sum 13m²+12m+6+2R. Direct expansion gives the output

    C+G(u)+η,
    C=7F(m)+6F(m+1)+mR,
    G(u)=364u³−3u²−(R+3)u.

The singleton need not balance its own motion: the two six-index centers carry exactly the opposite linear motion. Its residual cubic has a turning point near H rather than a large left-to-right slope everywhere. Taking a window just past this point lets the fine star bridge all coarse steps.

## A single interval, not eight different fibers

Take H+1≤u≤U=floor(33H/32) and 100H²≤η≤850H². Both η and β are bounded above and below by positive constant multiples of H²: B(u)≥(1092−78(33/32)²)H²>1000H². For H even, R≡0 mod8. Each column gives fixed residues of u and η realizing the indicated residue of G(u)+η:
    
    output     0 1 2 3 4 5 6 7
    u          1 1 0 0 1 0 0 2
    η          2 3 2 3 6 5 6 1
    β          6 5 6 5 2 3 2 3

All η and β residues lie in {1,2,3,5,6}, so none is forbidden for three squares and none is divisible by four. G is increasing on [H+1,U]. Its derivative there is bounded by 1092((33/32)²−1)H²<70H², so a step of eight increases G by <560H². The η range has width 750H²−O(1) on each marked residue; successive translates therefore overlap or touch on their own residue class. Each class starts with u≤H+8 and ends with u≥U−7. Since G(H+8)−G(H)=O(H), all eight progressions include their class in the common interval

    [C+G(H)+110H², C+G(U−8)+840H²].

Every one of these integers is in the same two-moment fiber. Expanding G at H gives the stated length; replacing U by 33H/32 changes endpoints by O(H²).

## Distinctness and target transfer

Use the same [large-core three-square direction theorem](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) as in the fourteen-slot bank, from [Duke–Schulze-Pillot](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf). On each admissible large radius, choose one of finitely many positive-octant patches whose coordinate-projection intervals are disjoint (both within and between patches). For the η vector the singleton forbids at most one magnitude. For the β vector it and the six placed indices forbid at most seven magnitudes. Two, then eight, disjoint patches suffice. This makes every pair internally distinct and all 13 indices mutually distinct; every magnitude is <34H, while the two pair centers have size >48H. In fact a weaker quantitative statement suffices: [Gauss's primitive three-square/class-number formula](https://www.researchgate.net/profile/Antonio-Cordoba/publication/41224066_Topics_in_analytic_number_theory/links/55085c0b0cf2d7a28128b59f/Topics-in-analytic-number-theory.pdf#page=8) and Siegel's bound give r₃(n) ≫ε n^(1/2−ε) on these five residues, including nonsquarefree n by the quadratic order conductor formula. A forbidden magnitude or a repetition in absolute value accounts for Oε(n^ε) representations via the binary forms x²+y² or x²+2y². Thus the proof does not require a specified angular shape.

The common interval's left endpoint is a polynomial in H with a positive cubic leading coefficient: C contributes the fixed positive bulk and G(H)=−728H³−3H²−3H. At even H, consecutive starts differ by O(H²), so the cubic-length intervals overlap on a final ray. For O(x)=4F(x)+x and x³=6F(x)+x, use the same fiber. Its index sum is 13m+6, unit-slope in h modulo both 4 and 6. For each fixed h the corresponding arithmetic progressions also overlap for large even H. Vary h over all residues to obtain the octahedral and cube claims **without an additional summand**. The two-rail chart here still preserves the marks needed by the [Moore volume dictionary](https://github.com/eliottcassidy2000/math/blob/7112575b504a0db8f20572c0c49fce2aa2f676b5/research/pollock-moore-two-rail-octahedral-balls-and-first-deficit.md); a ball volume alone cannot supply the two admissible square radii.

The [same five-family affine transform](https://github.com/eliottcassidy2000/math/blob/b4ad7daf6023fd82fdda1e2f138837ad6c0abc8d/research/pollock-fixed-height-octahedral-cubic-rails-from-tetrahedral.md) gives the two other cubic families. For icosahedra the step is 15 and the offset is (7S−5Q)/2. Modulo 5 this is (m+2)/2, so first choose h modulo 5. Replacing R by R+8k with k=0,1,2 leaves the square residue table unchanged and then varies this offset by −40k, filling the residue modulo 3. The bounded change to R leaves every height estimate valid. For dodecahedra the step is 27 and the offset is (11S−9Q)/2 = (−117m²+35m+12)/2−9R. The difference at m,m' is (m−m')(35−117(m+m'))/2; the second factor is a 3-adic unit. Thus varying h modulo 27 covers all phases. For both transfers one can take H over sufficiently large multiples of 270 so each fixed choice of h,k has a constant residue along its entire ray. This yields **13 distinct positive summands for all sufficiently large prescribed integers in all five families**, with no padding.

## Why just deleting the singleton fails in the equal-star model

In a fixed-moment bank of exactly two three-pair stars with integral centers c,d and no other slots, c+d is fixed by the index sum. Center at their midpoint t=(c+d)/2, with respective square budgets η,β. The output has the form K+(c−d)(η−β)/2, where K depends only on the two fixed moments. Here 2K is integral: put V=Σ(x−t)² and calculate 2K=4(t³−t)+tV. If t is integral this is immediate; for half-integral t, the two half-integral contributions cancel since the index sum is even and V=Q−12t² is odd. If all indices are O(H), then |c−d|=O(H) and |η−β|=O(H²). A consecutive interval of length comparable to H³ would contain an integer N with |2N−2K| a prime or twice a prime of size comparable to H³, choosing odd prime when 2K is odd and twice a prime otherwise. This follows from the prime number theorem on a subinterval of fixed relative length after dropping a region close to K. Neither such integer factors can fit the two budgets. Thus two *equal-sized reflected stars* alone cannot produce cubic-length intervals at cube-root height; this is not an exclusion for general 12-slot banks.

## Replay

~~~js
const U=[1,1,0,0,1,0,0,2], E=[2,3,2,3,6,5,6,1], A=[1,2,3,5,6];
const mod=(x,m)=>(x%m+m)%m;
function trace(u,R){return 364*u**3-3*u*u-(R+3)*u;}
for(let j=0;j<8;j++){
 const u=U[j], e=E[j];
 if(mod(trace(u,0)+e,8)!==j||!A.includes(e)||!A.includes(mod(-78*u*u+6*u-e,8)))throw j;
}
for(const H of [128,256,1024]) {
 const R=1092*H*H,m=50*H,C=7*(m**3-m)/6+6*((m+1)**3-(m+1))/6+m*R;
 for(let j=0;j<8;j++){
  const a=H+1+mod(U[j]-H-1,8),b=Math.floor(33*H/32);
  for(let u=a;u<=b;u+=8){
   if(u+8<=b && trace(u+8,R)-trace(u,R)>=750*H*H-8)throw "gap";
   let p=100*H*H+mod(E[j]-100*H*H,8);
   let q=R-78*u*u+6*u-p;
   if(q<100*H*H||mod(trace(u,R)+p,8)!==j)throw "geometry";
  }
 }
 // Check expansion independently on arbitrary triples of offsets at each center.
 for(let u=H;u<=H+5;u++){
  const V=[1,3,5],W=[2,4,H],s=x=>x.reduce((z,y)=>z+y*y,0);
  const rr=s(V)+s(W)+78*u*u-6*u,cc=C+m*(rr-R);
  const x=[m+12*u,...V.flatMap(a=>[m+1-u-a,m+1-u+a]),
                    ...W.flatMap(a=>[m-u-a,m-u+a])];
  if(x.reduce((z,y)=>z+y,0)!==13*m+6||
     x.reduce((z,y)=>z+y*y,0)!==13*m*m+12*m+6+2*rr||
     x.reduce((z,y)=>z+(y**3-y)/6,0)!==cc+trace(u,rr)+s(V))
      throw "expansion";
 }
}
const iv=new Set(), dv=new Set();
for(let h=0;h<27;h++) for(let k=0;k<3;k++) {
 const m=50*270+h,R=1092*270**2+8*k,S=13*m+6,Q=13*m*m+12*m+6+2*R;
 iv.add(mod((7*S-5*Q)/2,15)); dv.add(mod((11*S-9*Q)/2,27));
}
if(iv.size!==15||dv.size!==27)throw "transferred residues";
console.log("residue, overlap, and expansion checks passed");
~~~
