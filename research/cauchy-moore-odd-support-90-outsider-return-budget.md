# Returning the degree charge rules out Moore support 89

**Conditional on Moore-57.** In characteristic p≥5, a nonempty vector supported on S with zero neighbor sum off S has |S|≥90. At 90 it must consist of exactly 45 copies of one coefficient and 45 of its negative. For actual −8 or +7 eigenvectors the lower bound is 91 in characteristic p≥13, and for +7 also in characteristic 11. No witness is asserted.

Use [Hardy's variance and rebound budget](https://github.com/eliottcassidy2000/math/blob/4923b8a427af62f4755341dc9124ff2d431181d1/research/hardy-moore-odd-prime-support-at-least-89.md), following [Fermat's variance identity](https://github.com/eliottcassidy2000/math/blob/7981b20be5f20fb0e31b14e13886576f296d23e7/research/fermat-moore-odd-eigenleg-support-at-least-85.md) and [Weil's explicit negative-partner bound](https://github.com/eliottcassidy2000/math/blob/1d6f979ac9b689f6246ea5e42f7d025a3c8550d8/research/weil-moore-odd-support-86-coefficient-pair-extrema.md). M=a+b labels the largest opposite-value pair with a≥b; L=s−M is the outsider count; K=115−s. Write E(v)=Σ_(u∼v,u∈S)(d(u)−1), and c(v) for the number of negative partners of v. The singleton test gives
    E(v) ≤ d(v)−K+c(v),   d(v)≥K−c(v).
The no-triangle/no-square rules enter here through the original disjoint slot encoding.

## Charge the rebound to the vertex that sent it

Take an outsider w of degree d. It has c(w)≤L−1, and at least max(0,d−L+1) neighbors in the large class. Every such neighbor v has c(v)≤a and must pay d−1 in its own E(v) because it sees w; its degree minus one is at least K−a+d−2. Those degrees come straight back into E(w). Consequently
    max(0,d−L+1) max(0,K−a+d−2) ≤ d−K+L−1.
This is stronger than merely charging the high degrees to global variance. In the integer replay at s≤90, the averaged outsider lower bound has J>0 whenever L>0 in the loop, so it still supplies an outsider of degree d≥1+ceil(J/L) even if we assume only the exterior equation (isolated support vertices elsewhere are allowed). No positive minimum internal degree is used.

Appending the return test to Hardy's replay kills both weight-89 profiles. At 90 the only profiles left are (M,a,b)=(88,47,41),(89,48,41),(90,45,45).

* For (88,47,41), each of the two outsiders has d≥24, the return inequality rules out d≥25, and the singleton test then forces c(w)=1 and E(w)=0. They cannot be adjacent, and all 24 neighbors of each have degree one, so none can be shared. Those neighbors must all belong to the smaller class: a large-class neighbor has c=41, so its degree minus one is at least 25−41+24−2=6. Forty-eight distinct neighbors do not fit in 41 places.
* For (89,48,41), the lone outsider has c=0, degree exactly 25 by the return test, and E(w)=0. There are 32 exterior slots. Every such slot has at least two receipts (no opposite outsider); the total of 89 other support vertices leaves exactly 64 receipts after the 25 internal singleton slots. Thus every exterior slot has two receipts. They must be two marks of the same sign: opposite signs would leave the outsider uncanceled. The sign is forced to be the same across all 32 slots, because in characteristic p≥5 the two possible sums ±2b₀ of a nonzero coefficient b₀ are distinct. Sixty-four distinct marks cannot fit in the larger class of size 48.

## The balanced 90 case under the interior equation

When a=b=45 there are no cancelling three-term exterior slots. Let d₀(v) count same-sign neighbors in S. Double-charging nonsingle exterior slots gives E(v)≤2d₀(v)+8 (here h=32). Summing implies Σ d(v)(d(v)−1)≤2Σd₀(v)+8s≤2Σd(v)+8s. If every degree is at least five this is impossible, since d²−3d≥10 at d≥5. For a λ-eigenvector, d₀(v)−d₁(v)≡λ mod p, so each d is at least the least absolute representative of λ. For λ in {7,−8} and p≥13 that is at least five. At p=11 and λ=7, d≥4; at d=4 all four neighbors would be opposite and E(v)≥4·3=12, violating E(v)≤8. Degree five cannot give the required parity or residue. Thus d≥6 everywhere in that case too.

## Integer replay, extending Hardy by one returned-charge line
```js
for(let s=76;s<=90;s++){
 let keep=[];
 for(let M=2*(114-s);M<=s;M++){
  let L=s-M,K=115-s,P=2*Math.floor(L*L/4);
  for(let a=Math.ceil(M/2);a<=M;a++){
   let b=M-a,D=s*(s-114)+2*a*b+P;
   let f=c=>Math.max(0,85-c-Math.floor((s+L)/2),Math.ceil((229-s)/3)-c-L-1);
   let T=D-a*f(b)**2-b*f(a)**2;
   if(T<0)continue;
   let J=L*(114-s)-P, A=(170-s-L)*M-4*a*b-2*L,
       B=(225-s-3*L)*M-6*a*b-3*L;
   if((A>0&&A*A>4*L*T)||(B>0&&B*B>9*L*T))continue;
   if(L){
    if(J<=0)throw Error("outsider lower bound needs J positive");
    let d=Math.max(1,1+Math.ceil(J/L)),e=Math.max(0,d-L+1);
    let G=Math.min(...[a,b].map(c=>Math.max(0,Math.max(0,K-c+d-2)**2-f(c)**2)));
    if(J**2+L*e*G>L*T)continue;
    if(!Array.from({length:Math.max(0,58-d)},(_,i)=>i+d).some(h=>
        Math.max(0,h-L+1)*Math.max(0,K-a+h-2)<=h-K+L-1))continue;
   }
   keep.push([M,a,b]);
  }
 }
 const expected=s===90?[[88,47,41],[89,48,41],[90,45,45]]:[];
 if(JSON.stringify(keep)!==JSON.stringify(expected))throw Error(JSON.stringify({s,keep}));
}
```

The old [two-rail integral comparison](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md) distinguishes the projector legs at 3; the present budget does not apply there because same-sign triples can cancel. Positivity, variance, and the signed partner constraint are different inputs. The new local step retains the incidence that actually returned the charge rather than spending it only through a global norm.


## Sharpening: 90 survives only in characteristic five, with a forced integral plane

For the sole remaining balanced pair, let U(v) count exterior slots seeing only v's sign. Since each opposite mark appears in at most one slot, U(v)≥12−d(v). Each of these pure slots costs at least three excess receipts, not the two already charged to nonsingle slots. The single-receipt count is at most 45−d₁(v), where d₁ is the opposite-sign internal degree. Thus at s=90,
    32 ≥ E(v) + 2(57−d(v)−(45−d₁(v))) + 12−d(v),
or E(v)≤3d₀(v)+d₁(v)−4. On summing, nonnegativity gives exactly
    Σ_(v∈S)(d(v)−2)² + 2Σ_(v∈S)d₁(v) ≤ 0.
All support degrees are therefore two and all support edges stay within a sign. Every exterior slot at v is either one of 45 opposite-sign pairs or one of 10 pure slots, with pure cost exactly three, hence exactly five support contacts of that sign. This cannot cancel for p≥7. Thus the boundary is sharpened to **support at least 91 for either eigenleg in all prime characteristics p≥7, using only exterior equations**. In characteristic five, a support of size 90 is possible only in the following structure (no existence claim):
* Each 45-site shore induces a disjoint union of cycles, of lengths at least five. The 45×45 opposite pairs each have one distinct exterior pair vertex.
* There are 90 pure exterior vertices per sign, seeing five same-sign support sites each. On one sign shore the pure blocks cover exactly the pairs at cyclic distance neither one nor two within their component (and all pairs between distinct components). The leave consists of the squares of the induced cycles, where the square joins vertices at distance one or two.
* Let z be the signed unit vector on the support and t the signed unit vector on the pure sites. Then Az=2z+5t. Applying A²+A=56I+J, with Jz=0, gives At=10z−3t. The real orthogonal legs are 2z+t and z−t, with eigenvalues +7 and −8; their norms squared are 540 and 270. They sum to 3z, and their primitive lattice has index three in Zz+Zt. This is a genuine index-three counterpart to the index-five characteristic-three equality plane, with no in-plane lift of z itself to just one eigenleg mod five.
