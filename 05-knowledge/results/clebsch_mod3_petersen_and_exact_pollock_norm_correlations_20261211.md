# The triadic Pollock shell: Petersen geometry, exact density, and shifted correlations

Let H={x in Z_3^5 : sum x_i=0}, P=(sum x_i³)/3=e₃(x), and Q=(sum x_i²)/2 on H. This is the same five-slot fixed-sum slice as the [dyadic calculation](https://github.com/eliottcassidy2000/math/commit/f332c0d3ff78e04648f613c2acc0966784403a71) and the [nodal calculation at five](https://github.com/eliottcassidy2000/math/commit/f4bb5290d8c28d027e2b7a98695b6b8d19702aa2), not the unsliced Pollock conjecture. The division by 3 is essential: the unreduced cube sum vanishes identically modulo 3 after imposing the sum constraint.

## Exact norm density

For every k>=1 the number of primitive x in H/3^k H with P=0 and Q=d is 3^(2k) times
       
    c(d mod 3) = 20/9 if d=1, 30/9 if d=2, and 0 if d=0.
       
For the unnormalized equation sum x_i³=0 modulo 3^k, take three times these counts for k>=2. For a nonzero target d, write v_3(d)=v. In the normalized problem the full local density is
       
    F(d) = 0                                      if v is odd,
    F(d) = 3^r c(d/3^(2r) mod 3)                 if v=2r.
       
In the unnormalized problem it is 3F(d). These formulas give both a local image and an exact multiplier.

Proof: on the sum-zero hyperplane over F_3 the nonzero solutions of e₃=0 are exactly one plus and one minus with three zeros (20 vectors), or two plus and two minus with one zero (30 vectors). Three nonzero entries would be all the same sign and give e₃ nonzero. Five nonzero entries would have one sign occurring once and the other four times, giving e₃=±2, again nonzero. The two allowed patterns have norm respectively 1 and 2 modulo 3. If e denotes an eliminated coordinate and b a free one, the derivatives of P,Q are b²−e² and b−e. At each allowed primitive point there are three distinct residues among the five coordinates, so those two rows are independent by a Vandermonde minor. Every base vector thus has exactly 3^(2(k−1)) lifts to fixed P,Q digits through level k. More generally, with coordinate precision K and equation precisions k_P,k_Q between 1 and K, the count per permissible residue vector is 3^(4K−k_P−k_Q−2), by the same smooth coordinates. This proves the factor of three and, on putting x=3^r y and using precisions K=k−r, k_P=k−3r, k_Q=k−2r, proves the scaling law. Each of the two unit residues is really attained at all depths. Only x=0 has exact P=Q=0 over Q_3.

## Exact shifted correlations of the local factor

With Haar probability on Z_3, ∫F=25/9. For every h != 0,
       
    ∫ F(d)F(d+h) dd =
        (1300r+1850)/243           if v_3(h)=2r,
        1300(r+1)/243              if v_3(h)=2r+1.
       
For the raw cube equation use nine times this correlation. In particular F is in L^q for q<2 but not L², and its finite nonzero-shift correlations diverge linearly in the depth of the shift. This is a statement about additive shifts of the normalized local multiplier, not simultaneous integral representation.

To prove the formula, let c₁=20/9,c₂=30/9 and s=c₁+c₂. Integrating each even valuation layer gives ∫F=s/2 and ∫_(3Z₃) F=s/6. For v_3(d)<v_3(h) each nonzero contribution comes from an even valuation layer with the same unit digit on both factors. Each such layer contributes A=(c₁²+c₂²)/3=1300/243. In the deeper ball 3^v Z₃, if v is odd, nonzero contributions would require both d and d+h to be divisible by 3^(v+1), impossible. If v=2r is even, scaling by 3^(2r) cancels the measure against the product scaling and reduces to a unit shift. For a shift of 1 modulo 3, the constant classes contribute c₁c₂/3 and the two adjacent-to-zero classes contribute s·(s/6), for a total B=1850/243. The other unit shift gives the same answer by swapping roles and translation. Summing the layers gives the stated parity split.

## The original five slots are visible in the triadic geometry

Use the flat cubic model P=0 on H. It is smooth even over an algebraic closure of F_3: a singular point would have all five squares equal, so after projective rescaling its five slots would be ±1, and the preceding sign-count test excludes it. Classifying the 25 rational projective points by support gives 10 weight-two points (edges ij of K_5) and 15 weight-four points.

The 15 rational lines correspond to two disjoint edges in K_5: their vectors have opposite coordinates on each chosen pair and zero in the omitted slot. Each line has two weight-two and two weight-four points. To see there are no others, note that all four F_3-points of any rational geometric line must have allowed weights. Two weight-two points with overlapping support would give an intervening weight-three point, and two with disjoint support span one of the displayed lines. A line with at most one weight-two point would have two weight-four points. If they have different omitted slots then the supports of their sum and difference have total weight seven, impossible for two allowed weights. If the omitted slot is the same, distinct projective representatives agree on two slots and disagree on two, so the sum and difference are weight-two. This proves the enumeration without using the generic line count.

The ten weight-two points have rational-line degree three, and the fifteen weight-four points degree two (the latter split into exactly two positive-to-negative matchings). Thus the unweighted incidence already distinguishes the norm strata. Join two degree-three points when they share a line: this is the Petersen graph KG(5,2), its vertices the original edges of K_5 and adjacency disjointness. Its five independent sets of size four are the five stars of K_5: any intersecting family of two-sets without a common element has size at most three. Consequently an incidence automorphism permutes the five stars, and the induced action on the degree-three points is faithful. The lines are determined by their two degree-three points; the degree-two points are determined by their two lines. Slot permutations realize all S_5. Compare the [dyadic doily](https://github.com/eliottcassidy2000/math/commit/f332c0d3ff78e04648f613c2acc0966784403a71), where the geometry instead has an unmarked six-slot symmetry. This distinction applies to the rational point-line configuration, not the algebraically closed automorphism group.

The prime-to-3 line-label cover is also unramified here: smoothness gives a finite étale line scheme and the generic fifteen rational lines plus six pairs over Q(√5), as in the prime-five note, extend to 15 Z_3 sheets and six unramified quadratic sheets (x²−x−1 is irreducible modulo 3). There is no ramified doubling at 3. As a method analogy, the [recent Paley torus certificate](https://github.com/eliottcassidy2000/math/commit/743d67ad4bd6d9826e7a96c5eb3ec808b0dcacb6) also reconstructs from a small physical incidence: here the relevant reconstruction is the five stars, not a choice of spectral representative.

## Exact replay

The census checks both normalized and raw primitive congruences through modulus 27, as well as all rational points, lines and their incidence degrees in characteristic three.

```js
const mod=(a,p)=>((a%p)+p)%p;
const cert=[];
for(const m of [3,9,27]){
 let P=[0,0,0],C=[0,0,0],P0=Array(m).fill(0),C0=Array(m).fill(0);
 for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)for(let d=0;d<m;d++){
   const e=-a-b-c-d;
   if(![a,b,c,d].some(x=>x%3))continue;
   const S=a**3+b**3+c**3+d**3+e**3;
   const Q=(a*a+b*b+c*c+d*d+e*e)/2,q=mod(Q,m);
   if(S/3%m===0){P[q%3]++;P0[q]++;}
   if(S%m===0){C[q%3]++;C0[q]++;}
 }
 for(let q=0;q<m;q++){
   const base=q%3===1?20:q%3===2?30:0;
   if(P0[q]!==base*(m/3)**2 || (m>3&&C0[q]!==3*P0[q]))throw Error([m,q]);
 }
 cert.push([m,P,C]);
}
const norm=v=>{const a=v.find(x=>x);return v.map(x=>x*a%3).join("");};
const pts=[];
for(let i=0;i<3**4;i++){
 const v=Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3);
 if(!v.some(Boolean))continue;
 v.push(mod(-v.reduce((a,x)=>a+x,0),3));
 if(v.join("")!==norm(v))continue;
 const C=v.slice(0,4).reduce((a,x)=>a+x**3,0)-v.slice(0,4).reduce((a,x)=>a+x,0)**3;
 if(C%9===0)pts.push(v);
}
const seen=new Map(),set=new Set(pts.map(norm));
for(let i=0;i<pts.length;i++)for(let j=0;j<i;j++){
 const a=pts[i],b=pts[j],l=[norm(a),norm(b),norm(a.map((x,i)=>(x+b[i])%3)),norm(a.map((x,i)=>mod(x-b[i],3)))];
 if(l.every(x=>set.has(x)))seen.set(l.sort().join("/"),l);
}
const counts=[0,0,0,0,0,0];
for(const v of pts){let n=0;for(const l of seen.values())if(l.includes(norm(v)))++n;const w=v.filter(Boolean).length;if(n!==(w===2?3:2))throw Error("incidence");counts[w]++;}
if(seen.size!==15||counts[2]!==10||counts[4]!==15)throw Error("geometry");
console.log({cert,lines:seen.size,counts});
```
