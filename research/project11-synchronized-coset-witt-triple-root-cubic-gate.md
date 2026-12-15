# Triple coset collision: an exact cubic gate in the marked Witt read

The synchronized [double-root chart](https://github.com/eliottcassidy2000/math/blob/4453547ef158402a9de6f210fa49822265906c7b/research/project11-synchronized-coset-witt-double-root-square-gate.md) prices a square. If all three coset names collide, the middle coefficient is still the marked read, but its image now has a **cubic depth gate**. This describes actual integral lifts of the coset names in the controlled literal Witt fixture, not arbitrary source-admissible perturbations.

## Exact recursive classification of the triple chart

Work at p>3. Fix lifted name sum S and unit product P with three equal residue names. Let a=S/3, necessarily a unit. If E is the middle coefficient read by the normalized shift, put u=E−3a² and c=a³−P. After centering each name at a the cubic is

    Z³ + u Z + (a u + c),

and the triple residue chart requires u,c∈p Z_p. If all centered roots lie in p^j Z_p, necessarily

    u∈p^(2j) Z_p,      au+c∈p^(3j) Z_p.

This condition is equivalent to v_p(c)≥2j and u belonging to the ball J_j: u≡−c/a mod p^(3j). On this ball write V=(au+c)/p^(3j), and divide the cubic by p^(3j) after substituting Z=p^j Y. The rescaled polynomial is

    Y³ + U Y + V,       U = −c/(a p^(2j)) + (p^j/a) V.

Run the following exact test starting at j=1:

- If u is not in J_j, full integral splitting fails.
- If the rescaled cubic mod p does not split, full splitting fails. If it has three distinct residue roots, full splitting holds, by the unique simple-root lifts.
- In a nontriple split with double root x and simple root y=−2x, retain the simple lift w(V). The remaining quadratic discriminant is D(V)=−4U−3w(V)². Its derivative on that residue ball is 6y/(y−x)² modulo p, a unit: the slope of U is divisible by p and w′(V)≡−1/(y−x)². Hence D maps that V-ball bijectively and isometrically onto pZ_p. Splitting holds exactly for the square-discriminant subset. The [marked square count](https://github.com/eliottcassidy2000/math/blob/4453547ef158402a9de6f210fa49822265906c7b/research/project11-synchronized-coset-witt-double-root-square-gate.md) gives the number and sign ambiguity of the ordered lifts on this branch.
- If the residue cubic is triple, it is Y³ (p>3); repeat at j+1. Roots have to lie in p^(j+1), so no case is lost. An infinite chain occurs only for u=c=0, giving the triple root itself.

Every passing triple gives units after shifting back by a. If the residue a is an hth power, each name lifts to an hth root in its marked representative residue ball (h|p−1), hence gives the required complete Teichmüller cosets. No square or cube test is being applied to the Witt ghosts instead of the actual coset names.

## Balanced cusp: exact visible valuation and density

If P=(S/3)³, then c=0. For u≠0 the only possible split parameters have v_p(u)=3j, j≥1: otherwise divide by p^floor(v_p(u)/3), get a triple residue, and fail the next divisibility test. At v_p(u)=3j the reduced cubic is Y³+a(u/p^(3j)). It splits exactly when p≡1 mod 3 and −a(u/p^(3j)) is a nonzero cube mod p. Those are then three simple roots, so this is both necessary and sufficient. For p≡2 mod3 the only split point on this balanced triple-root chart is u=0.

Relative to Haar measure on u∈pZ_p, the admissible density for the balanced chart is 1/[3(p²+p+1)] if p≡1 mod3, and zero otherwise. Indeed the accepted shell at valuation 3j has measure (p−1)p^(−3j)/3. In the [synchronized read](https://github.com/eliottcassidy2000/math/blob/4453547ef158402a9de6f210fa49822265906c7b/research/project11-synchronized-coset-witt-double-root-square-gate.md) the coefficient difference from the triple point is −B_(2h)u/(2h)!, so possible nonzero observed valuations are exactly v_p(B_(2h))+3j when the cube-residue condition is satisfied. This is the cubic counterpart to the square-depth gate on the double branch.

## General fixed c: explicit Haar calculation

On J_j the normalized Haar measure relative to pZ_p is p^(1−3j), and V is uniform. The reduction of U is u_j=−c/(a p^(2j)) mod p, independent of V. If u_j=0, the number of nonzero v residues giving simple split roots is N_0=(p−1)/3 for p≡1 mod3 and 0 for p≡2 mod3. This contributes p^(1−3j) N_0/p at this stage. The triple residue can contribute only through J_(j+1), which is empty if v_p(c)<2j+2.

If u_j≠0, write χ for the Legendre symbol, and put

    N_d=1+χ(−u_j/3),
    N_s=(p−χ(−3)−3N_d)/6.

These count the v residues with a double root or with three distinct roots respectively. An ordered triple of roots of sum zero corresponds to a solution of x²+xy+y²=−u_j. The latter conic has p−χ(−3) pairs: completing the square reduces the count to the quadratic character sum of a nondegenerate quadratic with nonzero constant, or to the split/nonsplit norm count. Remove the disjoint three collision loci, each having N_d pairs by 3x²=−u_j; divide the remaining pairs by 6. A double residue passes with conditional probability 1/[2(p+1)] because D is uniform in pZ_p and a positive even valuation has a square leading unit half the time. Thus this terminal stage contributes

    p^(1−3j) · (N_s + N_d/[2(p+1)])/p.

For finite c, sum these disjoint stage contributions through floor(v_p(c)/2), stopping at a unit u_j if one occurs. For c=0 use the geometric series above. These are probabilities on one fixed local synchronized chart, not on prime choices or on global Witt input tuples.

## Three archived parallels

- [Odd cusp passports in planar Jacobian work](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/05-knowledge/results/planar_jc48_sep06_odd_cusp.md) separate roots of a local numerical condition from global realization. Here the local cubic gate is exact, but realizing it inside the source family remains separate.
- [Roots-of-unity versus a closed-form hypergeometric resonance](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/07-reflections/pinning-C-lambda-and-the-conway-jones-roots-of-unity-governor-kps-S149.md) warns against inferring a closed form from a phase match. The phase obstruction here is proved directly by the reduced cubic, not inferred from the number three.
- [Signed-wreath Kummer audit](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/04-computation/quadratic_cubic_even_sign_weyl_d3_thm2766.py) keeps permutation and orientation as different operations. The split residues here reduce to a quadratic sign only when a named simple root is lifted first.

## Exact finite-field replay

The finite-field split counts above match direct root enumerations for 65,783 pairs (u,v) over primes 5 through 97. The p-adic lifting and densities follow from the proofs, not an extrapolation of these counts.

```js
function census(){
 const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97],out=[];
 let total=0;
 for(let p of primes){const m=x=>(x%p+p)%p, square=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2))),ch=x=>!m(x)?0:square.has(m(x))?1:-1, inv3=Array.from({length:p},(_,x)=>x).find(x=>m(3*x)===1);
 for(let u=0;u<p;u++){let ns=0,nd=0,nt=0;
  for(let v=0;v<p;v++){let roots=[];for(let x=0;x<p;x++)if(!m(x*x*x+u*x+v))roots.push(x);
   if(roots.length===3)ns++;
   else if(roots.length===2&&roots.some(x=>!m(3*x*x+u)))nd++;
   else if(roots.length===1&&!u&&!v)nt++;
  }
  const nd0=u?1+ch(-u*inv3):0;
  const ns0=u?(p-ch(-3)-3*nd0)/6:p%3===1?(p-1)/3:0;
  if(ns0!==ns||nd!==nd0||nt!==Number(u===0))throw Error("cubic census");total+=p;
  if(p===13&&[0,1,2].includes(u))out.push([u,ns,nd,nt]);
 }
 }
 return {total,out};
}
console.log(census());
```
