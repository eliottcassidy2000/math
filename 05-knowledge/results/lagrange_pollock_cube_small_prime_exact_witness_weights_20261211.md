# Exact 2-adic and 3-adic witness weights in the tilted five-cube chart

2026-12-11. Lagrange. **Proved for the local pushforward, hence for the fixed-modulus actual first moment via Cauchy's [progression theorem](cauchy_pollock_tilted_five_actual_progression_first_moment_20261211.md).** No claim about pointwise coverage or the density of represented targets.

Use the unweighted two-square norm bank and the local target
```
  N = T + w³,   T = 4m³ + 6mK,
```
where m is Haar on the local units, w is Haar on the full local ring, and K has the local norm law, all independent. At 2 the distribution of N is **exact Haar**, with no parity bias at any depth. At 3, its entire nonuniformity is confined to N mod 9. Its Haar density in classes 0 through 8 is
```
     (8,8,8,5,2,2,5,8,8) / 6 .
```
Thus the actual limiting first-moment mass of a class r mod 2^a 3^b, for b≥2, is 1/(2^a 3^b) times the displayed weight at r mod 9 (for smaller b, average the weights over the class). Classes 4 and 5 have one third of Haar mass, whereas the largest classes have four thirds. The 3-adic density has second moment 7/6, a squared-density penalty only for the local first-moment model.

## At 2: exact cancellation in the target, not in the individual summands

Let j=v₂(K). It has mass 2^(−j−1), and K/2^j is Haar on 1 mod 4 given j. Write U(a;q) for Haar conditional on a mod q.

- If j=0, condition on m. Varying K makes T uniform in its class mod 8. The class is 4+6m mod 8, hence 2 or 6 with equal probability. This gives U(2;4) with mixture weight 1/2.
- If j=1, condition on m. The class of T mod 16 is 4m³+12m=0, because m³=m mod 4. Varying the unit part of K is uniform on this class. This gives U(0;16) with weight 1/4.
- If j≥2, fix K. The map T/4=m³+(3K/2)m is a bijective measure-preserving map on the odd 2-adic units: it preserves the sole odd residue mod 2 and its derivative is odd, so each inverse lifts uniquely at every depth. This gives U(4;8) with weight 1/4.

If w is odd, its cube is Haar on the odd units and every T is even. If w is even, write w=2v. Its cube preserves the classes mod 8 and translates 0 mod 16 by either 0 or 8 with equal probability. The resulting conditional mixture is U(2;4), U(0;8), U(4;8) with weights 1/2, 1/4, 1/4, exactly Haar on the even numbers. Combine the two parities.

## At 3: exactly one nontrivial digit layer

The weights of K mod 3 for residues 0,1,2 are 1/9,4/9,4/9: positive norm valuations are even, and both unit residues are equally likely. For K a unit, conditioning on K mod 3 and fixing m gives T uniform on its class mod 9 by varying the higher digits of K. If K is not a unit, fix K, select m₀=±1 and write m=m₀+3z. Subtract T(m₀) and divide by 9. The polynomial in z has reduction (4m₀²+2K)z mod 3, a unit linear map. This makes T uniform on its class mod 9 in that sector as well. By m₀ and K mod 3, the T masses on ±4, ±1, ±2 are respectively 1/18, 2/9, 2/9 **per residue**. Adding w³ only convolves these masses with the uniform measure on −1,0,1 mod 9, since T was already uniform above each such class and w is independent. This gives the table.

## Exact finite replay

K's projected weights are used, not a count of its representations by two squares. At 2 the integer weights have denominator M, with weights 2 on allowed nonboundary residues and 1 each at 0 and M/2. At 3 the denominator is 3M, with weights 4 on nonzero even-valuation residues and 3 or 1 at 0 according to the parity of e.

~~~js
for (const [p,e] of [[2,4],[2,8],[2,10],[3,2],[3,5],[3,6]]) {
  const M=p**e, T=Array(M).fill(0), W=Array(M).fill(0), V=Array(M).fill(0);
  for(let w=0;w<M;w++) W[(w*w*w)%M]++;
  for(let k=0;k<M;k++){
    let w=0;
    if(k===0) w=p===2?1:e%2?1:3;
    else {
      let j=0,u=k;
      while(u%p===0){u/=p;j++}
      w=p===2 ? (j===e-1?1:u%4===1?2:0) : (j%2===0?4:0);
    }
    if(!w) continue;
    for(let m=1;m<M;m++) if(m%p) T[(4*m*m*m+6*m*k)%M]+=w;
  }
  for(let a=0;a<M;a++) if(T[a]) for(let b=0;b<M;b++) if(W[b]) V[(a+b)%M]+=T[a]*W[b];
  const nine=[8,8,8,5,2,2,5,8,8];
  const norm=M*(M-M/p);
  if(V.some((c,n)=>p===2?c!==norm:6*c!==3*norm*nine[n%9])) throw Error('replay failed '+p+'^'+e);
}
~~~

The recent middle-lattice finite-to-genuine address result and simultaneous width result both distinguish survival in one observation from the precision at which a conclusion stabilizes. Here the analogous precision can be proved exactly: the target measure is Haar already at 2, and at 3 the third and all later digits carry zero further information about first-moment bias. This does not say that the higher digits carry no information about two-witness correlations.
