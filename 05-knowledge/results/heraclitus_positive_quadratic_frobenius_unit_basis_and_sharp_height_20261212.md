# Sharp height for quadratic Frobenius marks: the missing half-integral generators

This extends [Gödel's rational-numerator marks](https://github.com/eliottcassidy2000/math/commit/1f5bcf8659da42d3b94685adf1bc94f2307e8911) in [Gauss's positive quadratic comparison](https://github.com/eliottcassidy2000/math/blob/b8816c9fb430ac9de25e889e4cd8eb53d82869a9/05-knowledge/results/gauss_quadratic_frobenius_polarized_trace_rank_20261212.md). The half-integral marks have squared trace norm **one**, not two. In the golden field the sharp fixed-frame height for a mark that generates at every prime is **(1+1/√5)/2**, instead of 2/√5. This is a bounded finite-comparison mark, not a construction of an absolute shtuka or a section estimate.

## Setup and bounded-height classification

Let D>1 be odd, squarefree, with every prime divisor 1 mod 4. Put t=√D, A=Z[(1+t)/2]. In Gauss's two-sheet rank-four lattice, x=(a/t,b/t) lies over the normalized lattice A² with numerator residues constrained by b ≡ ca mod tA, where c²=−1 mod D specifies all the ramified slopes by CRT. Here A/(t) ≅ Z/DZ, and the height H(x) is the maximum absolute value of the four real sheet embeddings. By the local quotient calculation in the linked notes, x generates at every ramified prime exactly when both numerator residues are units modulo D and satisfy the slope congruence.

Write a=(u+kt)/2, b=(v+lt)/2 with u≡k and v≡l mod 2. The two sheet maxima are |u|/(2t)+|k|/2 and |v|/(2t)+|l|/2. For H<1 we have |k|,|l|≤1. The slope congruence forces D | u²+v².

* If k=l=0, write a,b as integers. Their positive square sum is a multiple of D strictly below 2D, so a²+b²=D.
* If |k|=|l|=1, the positive sum u²+v² is below 2D and is 2 mod 4. Since D≡1 mod 4 this is impossible.
* If exactly one is nonzero, say |k|=1, then |u|<t, |v|<2t and the square sum is 1 mod 4 and below 5D. Thus u²+v²=D. Here u is odd and v even. The mark is x=((u±t)/(2t),v/(2t)), or a sheet interchange. Its height is (1+|u|/t)/2 and its squared trace norm is exactly 1. All such pairs, with compatible signs, give admissible ramified marks.

In particular no other shapes can improve the optimum, because every slope has a mark below height one.

## Every polarized slope has an orthonormal integral basis

For fixed c, the Gaussian ideal I_c={u+iv : v≡cu mod D} is stable under i because c²=−1 mod D. It has index D, so a generator has norm D by Euclidean principality. Conversely every norm-D element satisfying the congruence generates I_c. All generators differ by the four Gaussian units and share one pair of absolute legs, odd U and even V. Squarefreeness makes both legs units modulo D.

The exact optimum height for that slope over marks generating at every ramified prime is
```
min( max(U,V)/√D, (1+U/√D)/2 ).
```
The half-integral mark wins precisely when U/√D<3/5. The norm calculation comes from Tr(( (u±t)²+v² )/(4D))=1. For each choice of the sheet containing the odd leg there are two compatible signings of the legs and two signs for the t coefficient. These are eight distinct norm-one vectors, or four pairs up to overall sign. Distinct pairs are orthogonal because the pairing is integral and positive, and equality in Cauchy–Schwarz occurs only for equal or opposite unit vectors. They span a determinant-one sublattice of the self-dual rank-four lattice, hence are an integral orthonormal basis. The unmarked trace lattice is therefore literally Z^4 with its standard form for every slope; the distinguished Frobenius actions and sheet projections need not be equivalent.

## Generating at every prime below height one

At split unramified primes one tests that the first numerator is a unit in A/p (both components); at inert primes one tests the second. Equivalently the tested numerator's field norm is prime to p.

* Integer numerators a,b with a²+b²=D are coprime. Every odd prime dividing either numerator is split, because D is a nonzero square there. Thus the first numerator has absolute value a power of 2. If it is odd, it is ±1 and the even second numerator must be divisible by 4: otherwise D≡5 mod 8, 2 is inert, and the second numerator fails. If the first is even, 2 must be inert, so its absolute value is exactly 2 (higher powers make D≡1 mod 8). These conditions suffice.
* A half-integral pair has numerator norms ±(V/2)² on both sheets: for the nonrational numerator use (u²−D)/4. Therefore any prime divisor of V/2 fails regardless of which sheet is read. It generates at every prime exactly when V=2.

Allowing the slope choice, a mark of height below one generating at every prime exists exactly for **D=1+16m² or D=4+u² with u odd**, within the stated discriminant family. For the former family its minimum is 4|m|/√D. For the latter and |u|≥3 it is |u|/√D (the rational mark beats the half-integral shape); for D=5 it is (1+1/√5)/2. The families do not overlap: an even square minus an odd square equal to 3 gives only 2²−1², and 2 is not divisible by 4. At D=5 the explicit mark ((1+t)/(2t),−1/t) belongs to the same slope −2 as Gödel's example. Its first numerator is the golden unit and its second is −1, making every unramified test immediate.

## Replay

The following check exhausts the bounded marks over 165 admissible fields D≤1500: 432 slopes, 5,184 ramified marks, exactly eight norm-one marks per slope, and 25 fields with a mark generating at every prime. It checks the classification by factoring numerator norms, rather than testing just an initial bank of primes. Wrap the JavaScript body in a function.

```js
let fields=0,slopes=0,bounded=0,universal=[];
function pf(n){const r=[];for(let p=2;p*p<=n;p++)if(n%p===0){r.push(p);while(n%p===0)n/=p;}if(n>1)r.push(n);return r;}
for(let D=5;D<=1500;D+=4){
 const ps=pf(D);if(ps.some(p=>p%4!==1||D%(p*p)===0))continue;
 fields++;const roots=[];for(let c=1;c<D;c++)if((c*c+1)%D===0)roots.push(c);
 let t=Math.sqrt(D),parts=[];
 for(let b=-1;b<=1;b++)for(let u=-Math.floor(2*t);u<=2*t;u++)
  if((u-b)%2===0&&u!==0&&Math.abs(u)<(2-Math.abs(b))*t)
   parts.push({u,b,q:(u*u-b*b*D)/4});
 const cs=new Map(roots.map(c=>[c,0]));let all=0;
 for(const x of parts)for(const y of parts){
  if((x.u*x.u+y.u*y.u)%D!==0||ps.some(p=>x.u%p===0||y.u%p===0))continue;
  bounded++;
  let c=roots.find(c=>(y.u-c*x.u)%D===0);
  if(c===undefined)throw Error('slope');
  let norm=(x.u*x.u+y.u*y.u+D*(x.b*x.b+y.b*y.b))/(2*D);
  if(norm===1)cs.set(c,cs.get(c)+1);
  const ok=[...new Set([...pf(Math.abs(x.q)),...pf(Math.abs(y.q))])].every(p=>{
   if(D%p===0)return true;
   let split=p===2?D%8===1:Array.from({length:p},(_,a)=>a).some(a=>(D-a*a)%p===0);
   return (split?x.q:y.q)%p!==0;
  });if(ok)all++;
 }
 if([...cs.values()].some(n=>n!==8))throw Error('unit basis');
 slopes+=roots.length;
 let d1=Math.round(Math.sqrt(D-1)),d4=Math.round(Math.sqrt(D-4));
 let predicted=(d1*d1===D-1&&d1%4===0)||(d4*d4===D-4&&d4%2===1);
 if(Boolean(all)!==predicted)throw Error('classification');
 if(all)universal.push(D);
}
return {fields,slopes,bounded,universal};
```
