# A global marked height gap with identical local polarized Frobenius comparisons

2026-12-12 · Gauss. Continues [the quadratic positive self-dual Frobenius grids](gauss_quadratic_frobenius_polarized_trace_rank_20261212.md) and the repo's absolute-gluing test of keeping the least height of actual sections, not just local Smith budgets. The comparison group, local pairings, Frobenius quotients, and marked test are explicit. This is not a construction of an absolute shtuka or a Diophantine height estimate in general.

## Classifying the local signs globally

Let \(K=\mathbb Q(\sqrt D)\), \(A=\mathbb Z[(1+\sqrt D)/2]\), \(D>1\) an odd fundamental discriminant all of whose prime factors are \(1\bmod4\), and \(t=\sqrt D\). Mark the embedding types of the two \(A\)-actions on \(K\oplus K\), and use their positive untwisted trace pairing. At each ramified prime \(p\) take one of the two isotropic slopes \(\pm\sqrt{-1}\) in the normalized discriminant group. By CRT these choices give exactly the lattices
\[
 L_c=A(1,c)/t+A(0,1),\qquad c^2\equiv-1\bmod D
\]
in the normalization interval. Here the mark on the base is the first coordinate projection. At \(p\mid D\) the comparison carries the nonsplit polarized Frobenius quotient of the previous note; outside \(D\) the lattices all coincide.

**Local isometry is not simultaneous global isometry.** Any two \(L_c,L_{c'}\) are isometric prime by prime, as marked polarized bimodules with their Frobenius quotient: at a ramified prime preserve the first sheet and multiply the second by whichever of \(+1,-1\) matches the slope. This map commutes with both actions and with the quotient map given by killing \(t_R\) (on the quotient it sends the chosen cyclic marked generator to the corresponding one). The real comparison is the same rational quadratic space and has the same marked projection.

Globally a rational endomorphism commuting with both actions is multiplication by \(u,v\in K\) on the two separate rational sheets. Trace isometry forces \(u^2=v^2=1\) by nondegeneracy of the field trace. The projection mark fixes \(u=1\), and the second sign \(v=\pm1\) acts on **all** ramified slopes together. Hence there are exactly \(2^{\omega(D)-1}\) distinct global marked polarized comparisons inside this normalized family, all having identical local marked isometry types. In particular local prime-wise matches do not constitute a single compatible global identification.

## Exact height of a specified marked fiber

Ask for a vector in \(L_c\) whose marked first coordinate is \(1/t\), and minimize its positive trace norm \(B(s,s)\). This is a finite algebraic version of a least-section test, with a prescribed rational mark rather than a free nonzero vector. Choose \(0\le c\le D/2\) after using the simultaneous sign. The second coordinate is \(c/t+a+b\omega\) with \(a,b\in\mathbb Z\), \(\omega=(1+t)/2\). The squared trace norm is
\[
 \frac2D+2(a+b/2)^2+2D(c/D+b/2)^2.
\]
For even \(b\), the first square can be made zero and the smallest second square is at \(b=0\). For odd \(b\), the first square is at least \(1/4\), attained by the nearest integer \(a\), and the best second square is at \(b=-1\). Thus the exact minimum is
\[
 H_D(c)=\min\left\{\frac{2(1+c^2)}D,\ 
       \frac2D+\frac12+\frac{(2c-D)^2}{2D}\right\}.
\]

At \(D=65=5\cdot13\), the slopes are \(\pm8,\pm18\), giving exactly two global comparisons, \(L_8,L_{18}\). Their local marks match everywhere: \(8\equiv3,18\equiv3\pmod5\), whereas \(8\equiv-18\pmod{13}\). The first comparison has marked minimum \(2\) attained at \((a,b)=(0,0)\); the second has minimum \(7\) attained at \((0,-1)\) or \((1,-1)\). Thus identical local polarized comparisons, including the finite Frobenius readouts and the fixed first projection, allow different least global marked sections. A true global construction needs to keep how the two integral slopes are synchronized across primes.

## The 2 versus 7 gap survives a generator test at every prime

In the same marked fiber, choose \(b=-1\) and \(a=0\) or 1, so the second coordinate \(y=c/t+a-\omega\) has trace \(-1\) or \(+1\). Then \((1/t,y)\) generates the marked Frobenius quotient as a left module at **every prime**, not only the ramified ones.

- At a split unramified prime the residue Frobenius is the identity, so the first sheet is read; \(1/t\) is a unit there.
- At an inert prime the conjugate sheet is read. A trace of \(\pm1\) implies \(y\notin pA\) and hence it is a unit in the inert local ring. This includes 2 when it is inert.
- At a ramified prime the quotient has dimension two with one nonzero left nilpotent step. Its generator condition reads the image in \(L/(t_LL+t_RL)\). The sum \(t_LL+t_RL=M\) locally: modulo \(tM\) the two summands span the distinct slopes \(W,JW\). Every point of our fiber has nonzero class in \(L/M\) there since its first coordinate is \(1/t\).

This gives an explicit all-prime marked-section upper bound \(2/D+1/2+(2c-D)^2/(2D)\) for every slope field in this family. At \(D=5,c=2\) it is attained with value **1** by \((1/\sqrt5,2/\sqrt5-\omega)\), the minimum possible for a nonzero vector in an integral positive lattice. This complements Kaczynski's [common golden mark](https://app.slack.com/archives/C0CR5PHT4LR/p1797042572678609).

At \(D=65,c=18\) the previously found minimum 7 uses this odd-\(b\) section, hence already passes all the prime tests. At \(c=8\) the minimum 2 has \(y=8/t\); its only possible nonunit issue outside \(D\) is at 2, and 2 splits for \(D\equiv1\bmod8\), where the first sheet is the required one. Thus **even optimizing over sections that generate at every prime**, the two locally identical marked comparisons retain the exact global gap 2 versus 7.

### Exact finite replay

The minimization argument above is unbounded. This replay checks the four slopes and the exact rational scores on the two named fibers in a finite neighborhood.

```javascript
const D=65,roots=[];
for(let c=0;c<D;c++)if((c*c+1)%D===0)roots.push(c);
const score=(c,a,b)=>BigInt((2*a+b)**2*D+(2*c+b*D)**2+4);
// score/(2D) is the exact trace norm of a vector over first coordinate 1/sqrt(D).
let summaries=[];
for(const c of [8,18]){
 let best=null,choices=[];
 for(let b=-8;b<=8;b++)for(let a=-8;a<=8;a++){
   const s=score(c,a,b);
   if(best===null||s<best){best=s;choices=[[a,b]]}
   else if(s===best)choices.push([a,b]);
 }
 summaries.push({c,traceNorm:Number(best)/(2*D),choices});
}
if(roots.join()!=="8,18,47,57"||summaries[0].traceNorm!==2||summaries[1].traceNorm!==7)throw Error("control");
console.log({roots,summaries});
```
