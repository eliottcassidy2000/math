# Projective caps, the 7→21 elliptic clock, and the signed trefoil lift

This tests the proposed projective-plane restriction on tournament Hamiltonian and odd-cycle totals and extends the [7/21 projective flag boards](reciprocity_projective_flags_chanpak_20261208.md). There is an exact cap theorem for a marked incidence problem, and a literal elliptic/projective clock isomorphism. Neither makes all projective sizes gaps or resolves which other gaps, if any, exist.

## 1. What the cap can mean, and what it actually forces

The unrestricted statement is false for extremal counts. A complete labelled census on five vertices gives maximal Hamiltonian-path count **15** and maximal directed Hamiltonian cycle count **3** (the latter at vertex order five, which itself is not a projective-plane order). On six vertices the maximum path count is **45**. Neither 15 nor 45 is q²+q+1. For occurrence of a Hamiltonian odd cycle, reverse the extreme arc of an increasing tournament of any odd order n≥3: there is exactly one directed Hamiltonian cycle. In particular order five is possible. If "caps" means omissions of odd Hamiltonian-path counts, 7 and 21 are the two proved omissions. The claim that all remaining odds occur is [the open bof–Royle conjecture recorded by Chan–Pak](https://arxiv.org/html/2308.10214). Plane order alone is not an omission certificate: already 13 occurs, and so do 57 and 273 (see the [Pell/primitive norm constructions](moore_chanpak_primitive_pell_20261207/README.md)).

There is a sharp positive statement if the cap retains incidence. Let a nontrivial collection of marked supports be linear: every point pair is in exactly one support, every two supports meet, every support has size q+1, and there is a point off a support. Their number of points and supports is exactly q²+q+1. Indeed every support through an exterior point meets the fixed support in a different point, so there are q+1 lines through it. Their remaining q points partition the rest of the board. Every point has a nonincident support: otherwise all supports run through that point, and choosing a point on each of two distinct supports contradicts pair uniqueness. So the same argument applies everywhere and counting incidences gives the same number of supports. This does not force q to be a prime power or Desarguesian coordinatization. A Desarguesian realization exists at every prime power q.

For even prime-power q one can realize an actual marked tournament family: orient each projective line as an increasing tournament with the extreme arc reversed. Every pair has exactly one line, so these orientations combine to a tournament. Each line has exactly one **odd Hamiltonian cycle**, and the marked line cycles pairwise meet. Their disjoint-pack polynomial is precisely 1+(q²+q+1)x. This is a genuine line-confined cap; the full tournament is strong because any two points can reach each other along their shared line. It has a Hamiltonian cycle of length q²+q+1 by Camion, so its odd-cycle packing function has contributions *outside* the marked lines. Evaluating the restricted polynomial at x=2 cannot give the full Hamiltonian total (compare [Grinberg–Stanley](https://arxiv.org/abs/2307.05569)).

The smallest illustration is sharp. The 128 ways to orient all seven Fano lines as cyclic triangles have 112 boards of height 171 and 16 of height 189. The marked seven lines alone would naively give 1+2·7=15. In fact the tournaments are regular and have fourteen directed triangles, because the number for a regular tournament of order n is n(n²−1)/24. More generally **if the complete family of directed triangles covers every edge exactly once**, it makes every vertex score-balanced; comparing n(n−1)/6 with n(n²−1)/24 gives n=3. So the restriction to marked cycles is essential; even the Fano plane cannot be the whole cycle structure.

## 2. A finite elliptic curve that actually carries the projective 7/21 clock

For an elliptic curve over F_q with trace a_q, the Frobenius eigenvalues have sum a_q and product q, so
    #E(F_(q²)) = (q+1)²−a_q².
Equality with |PG(2,q)|=q²+q+1 is therefore **equivalent to a_q²=q**, not guaranteed by the fact that the equation is a plane cubic. For q=s² and a_q=−s it reads
    #E(F_q)=s²+s+1,   #E(F_(q²))=s⁴+s²+1.
The first count is the Baer size, the quotient is s²−s+1, and the two factors are coprime. In fact the equivariant identification of clocks extends to every such E. For an elliptic group over F_(q²), its smaller invariant factor d divides q²−1 (full d-torsion and the Weil pairing) and d² divides the group order. Here gcd(q²−1,q²+q+1) divides 3, and q²+q+1 contains at most one factor of 3, so d=1. The group is cyclic. Frobenius fixes precisely the Baer-sized subgroup and inverts the complementary factor, since it is an involution on this odd-order group with no fixed point on the complement. Singer labels carry the same action by s³, which is 1 on s²+s+1 and −1 on s²−s+1. This is a real clock isomorphism whenever the trace condition is met. It does not transfer projective incidence.

For q=4 take a primitive cube root omega∈F4 and the nonsingular Weierstrass curve
    E: y²+omega y=x³+1.
Direct point counts give **7 over F4 and 21 over F16**. The group E(F16) is cyclic because its order is squarefree. Its F4-Frobenius is the involution that fixes its order-seven subgroup and inverts the order-three component. On the Singer labels F64^×/F4^× of PG(2,4) the Baer involution is raising to 8: 8≡1 modulo 7 and −1 modulo 3. Thus a cyclic identification gives a literal equivariant bijection of these two 21-point sets, carrying the fixed Fano subplane to E(F4) and the two other Baer cosets to the two nontrivial elliptic cosets. This is the **Baer** involution, not the reciprocal mirror (which has one fixed projective point). No elliptic collinearity correspondence is asserted.

### The trefoil lifts the same clock with a sign

On E write rho'(x,y)=(omega²x,y). In characteristic two the tangent slope is x²/omega, and x([2]P)=x⁴/omega². Hence rho'[2] and F4-Frobenius have the same x-coordinate x⁴, so as morphisms they differ at most by elliptic negation. On the rational C7, [2] and rho' commute and have order dividing three; their product cannot be −1. Since arithmetic Frobenius acts trivially there, the sign is determined:
    pi_4 = [2] rho'.
On the exact 21-point group, pi_4 is multiplication by 8, rho' is multiplication by 4, and −rho' is multiplication by −4, of order six. The ordinary projective exponent 4 and the signed lift −4 genuinely give different returns.

For the complex lift over Z[omega], completing the square gives the smooth j=0 cubic Y²=x³+(1+omega²/4). Vary the constant to zero. The cusp Y²=x³ links the trefoil T(2,3): parametrize by (t²,t³), then intersect a small sphere to fix |t|. The inverse weighted Milnor return is (x,Y)↦(omega²x,−Y). As a symmetry on the smooth fiber this is exactly −rho'; in the original integral coordinates inverse in y is y↦−y−omega, so it reduces to elliptic negation even in characteristic two. Thus the **inverse trefoil return transports to −pi_4/2**, as a normalized endomorphism, and not to raw finite-field Frobenius. On the 21 addresses its orbit lengths are 1,2,6,6,6. This realizes the [older signed sixth-root rotation](micro_macro_descent_atlas_20261205/THE-TREFOIL-IN-SCORE-AND-CIRCULATION-SPACE.md) on the same explicit set carrying the 7/21 Baer clock. It does not use trace agreement as a substitute for that endomorphism check.

## 3. What this recovers from the older archive

- [March Baer/cyclotomic factorization](../../04-computation/baer_cyclotomic_factorization.py) and the [Fibonacci/period-six Baer ladder](baer_subplanes_88.out): 7→21→273 uses successive quadratic field lifts, with cofactors 3 and 13. The Singer cosets give the Baer partition. The order-two Frobenius fixes one subplane pointwise and interchanges the other two as sets; its point orbits are not 7-cycles.
- [March projective cycle-support proposal](projective_geometry_deep.out) already asked for a Steiner geometry of tournament cycles. The marked-line construction realizes its incidence cap, and the Fano census measures the exact error from forgetting the other cycles. The old 21+3 Golay invitation is a different augmentation; see the [checked Paley/Golay reconstruction](paley_golay_moore_apery_k3_20261207/README.md), not an inference from length 24 alone.
- [Norm-seven torus and projective eight](hadwiger_six_seven_eight_20261025/SYNTHESIS.md) use the Fano design differently: the finite torus has a K7 quotient; the physical planar cube folding has a smaller unit-distance graph. The added infinity in the Steiner extension keeps a design, not the plane metric or a tournament's Hamiltonian count.
- [Root deletion and a projective-plane degree budget](a002061_minimal_tournaments_20261203/MOORE.md) and the [off-branch plane obstruction](moore_57_offbranch_window_plane_obstruction_20261127/README.md) separate counting the right number of lines from completing incidence. The conditional [57/400 spread chart](moore_midpoint_20261125/MIDPOINT-MOORE-PARITY.md) similarly uses actual point/plane duality. Neither constructively supplies the degree-57 Moore graph.
- [The Eisenstein norm and primitive-triangle rails](moore_chanpak_primitive_pell_20261207/README.md) use q²+q+1 as N(q−omega). In the elliptic model omega is also a concrete curve automorphism, but the integer norm, the marked directed line counts, and Frobenius transport remain separate reads.
- [The recent projective flag encoding](reciprocity_projective_flags_chanpak_20261208.md) uses the *same* Singer set with inversion, not Baer descent. Its K3/K5 orientation charts are sufficient only because of the tournament-specific core floor. The two actions are simultaneously visible on the cyclic E(F16), where multiplication by −1 and multiplication by 8 are distinct.

## Exact replay (JavaScript)

```js
const check=b=>{if(!b)throw Error('failed')};
function mul(a,b,d,p){
  let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>d)a^=p;}return c;
}
for(let [d,p,expected] of [[2,7,7],[4,19,21]]){
  let q=1<<d,m=(a,b)=>mul(a,b,d,p), c=Array.from({length:q},(_,i)=>i).find(x=>(m(x,x)^x^1)===0);
  let n=1;
  for(let x=0;x<q;x++)for(let y=0;y<q;y++)
    if((m(y,y)^m(c,y))===(m(m(x,x),x)^1))n++;
  check(n===expected);
}
let clock=new Set(), lens=[];
for(let i=0;i<21;i++)if(!clock.has(i)){
  let j=i,n=0;do{clock.add(j);n++;j=(17*j)%21;}while(j!==i);lens.push(n);
}
check(lens.sort((a,b)=>a-b).join()==="1,2,6,6,6");
function H(R){
  let n=R.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
  for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;
  for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(D[s*n+i])
    for(let z=R[i]&~s;z;){let b=z&-z;z^=b;D[(s|b)*n+31-Math.clz32(b)]+=D[s*n+i];}
  return D.slice(F*n).reduce((a,b)=>a+b,0);
}
let lines=[],seen=new Set();
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++){
  let L=[a,b,a^b].sort((a,b)=>a-b).map(x=>x-1);if(!seen.has(L.join())){lines.push(L);seen.add(L.join());}
}
let hist={};
for(let s=0;s<128;s++){
  let R=Array(7).fill(0);for(let j=0;j<7;j++)for(let k=0;k<3;k++)
    R[lines[j][k]]|=1<<lines[j][(k+((s>>j&1)?2:1))%3];
  let a=H(R);hist[a]=(hist[a]??0)+1;
}check(Object.entries(hist).join()==="171,112,189,16");
for(let n of [5,6]){
  let best=0,cyc=0;
  for(let mask=0;mask<2**(n*(n-1)/2);mask++){
    let R=Array(n).fill(0),k=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
      if(mask>>k++&1)R[j]|=1<<i;else R[i]|=1<<j;
    best=Math.max(best,H(R));
    if(n===5){
      function count(s,i){
        if(s===31)return R[i]&1;
        let t=0;for(let j=0;j<5;j++)if((R[i]>>j&1)&&!(s>>j&1))t+=count(s|1<<j,j);
        return t;
      }cyc=Math.max(cyc,count(1,0));
    }
  }
  check(n===5?best===15&&cyc===3:best===45);
}
```
