# The third Hermite boundary is decided by a quartic integer

The [first two lattice boundaries](https://github.com/eliottcassidy2000/math/commit/0fc92b7a7ca458365887f0dcbe882d31f066f359) admit exact ties and, at the first, persistent mixed optimal widths. At the third boundary an arithmetic obstruction changes the answer: **no mixed optimum or persistent tie survives**. A single integer quartic selects all widths four or all widths five, for every fixed layer count and all sufficiently large admissible boards in the boundary window. This is non-effective in the board size.

Fix r≥2, choose a uniform k-set of n ports, and require odd occupancy in each layer, with k≡r (mod 2). Set x=√(3+√6), h=n−2k+1, N=n−1. Along any admissible sequence with n→∞ and h=x√n+o(1), put

    P(h,N)=h⁴+(8−6N)h²+3N(N−2).

Eventually the unique optimum is r−1 small layers of width **four** if P<0 and **five** if P>0, with one reservoir. P is eventually nonzero. Equivalently round the lower real threshold

    n_*(h)=h²+2−√((2h⁴−2h²+3)/3);

the width-four choice is the side n>n_*(h), because the other quartic root branch is far outside this window. The finite exceptions are real: the small replay includes an exact zero at (h,n)=(91,1522), and finite settings where correlation still reverses the single-layer preference.

## Exact adjacent-character comparison

Let R_l(k;n) be the expectation of the product of signs in a random l-set of a population with k negative signs among n. Draw one extra sign after the l-set. The difference of the two products is zero unless that extra sign is negative, in which case it is twice the old product. Conditional on that event, the old l-set is uniform in the remaining population. Thus for every l,

    R_l(k;n)−R_(l+1)(k;n) = (2k/n) R_l(k−1;n−1).

At l=4 the reduced population deficit is h. The numerator (N)_4 R₄(k−1;N) is P(h,N), as follows from the normalized recurrence. In particular P is a multiple of 4!=24, since the unnormalized Krawtchouk coefficient is integral. This identifies exact ties with the classical degree-four integral-zero problem studied by [Habsieger–Stanton](https://www-users.cse.umn.edu/~stant001/PAPERS/krhab.pdf); the argument below does not require a classification of its solutions.

## Why bounded numerators do not persist

Complete the square in N. For any fixed P=p the integral points satisfy

    3(N−h²−1)²=2h⁴−2h²+3+p.

The quartic on the right can have a repeated root only at h=0 (p=−3) or at h²=1/2 (p=−5/2): these are the critical points of 2h⁴−2h². The second is not integral p, and the first is excluded by P∈24Z. Therefore every admissible fixed-p equation is a nonsingular genus-one hyperelliptic equation, in the sense that its smooth projective model has genus one. By [Siegel's integral-point theorem](https://link.springer.com/book/10.1007/978-88-7642-520-2) it has finitely many integral pairs (h,N−h²−1). For any fixed M there are only finitely many p with |p|≤M, so |P|→∞ along admissible h→∞. This is the essential arithmetic separation, not a lower bound on the spacing of all real roots.

The excluded value is not cosmetic. With p=−3, take h²−6v²=1 and N=h²+1−2hv. The quartic equation then has an infinite Pell family on the same lower real branch, at bounded numerator. But n=h²+2−2hv gives n−h+1 odd, so no integer k exists. The old [three-way product collision Pell packets](https://github.com/eliottcassidy2000/math/commit/81180d18adfb095ab3ef81e4878cbca720d27804) suggested checking the singular packet separately rather than treating the entire quartic as genus one; its translated-interval result is unrelated to parity optimality.

## How the integer wins the spectral comparison

Use [Euler's uniform parity estimates](https://github.com/eliottcassidy2000/math/commit/fcc460988a381d474866ddb0364dec34b710bf62), choosing the biggest layer as reservoir. At the third root, widths 1,2,3 have unfavorable leading characters. With h=x√n+o(1), the width-four and width-five singleton terms have the same positive contribution of order n^−5/2: this is the h-centered boundary formula, using H₄(x)=0 and H₄'(x)>0. All larger widths lose that contribution, and unions of two widths at least four cost only O(n^−4). The uniform bound also treats large sums (replace them by their complements, which include the reservoir). Thus eventual maximizers have only widths 4 or 5 outside the reservoir.

Between any two such profiles, changing the number of fours by one changes the singleton contribution by −(2k/n)P/(N)_4. The total change from all non-singleton groups is O_r(n^−4). Since 2k/n→1 and |P|→∞, the singleton difference dominates in its *exact* sign. This yields unique all-four or all-five behavior. The first two boundaries have admissible bounded-numerator families; the third's singular Pell family fails the lattice parity test. The operation here is the fixed-size parity read of complete seam layers; the arithmetic criterion is on its character, not a claim about weighted probes or growing r.

## Finite replay

The replay uses exact common-denominator parity scores on 8,960 candidate profiles near the lower branch, records finite exceptions, and confirms 50 points on the inadmissible Pell branch. It does not prove finiteness by searching.

```js
function Q(h,N){h=BigInt(h);N=BigInt(N);return h**4n+(8n-6n*N)*h*h+3n*N*(N-2n)}
function scores(n,k,m){
 const s=BigInt(n-2*k),L=5*m,N=BigInt(n),fall=[1n],p=[1n,s];
 for(let l=0;l<L;l++)fall.push(fall.at(-1)*(N-BigInt(l)));
 for(let l=1;l<L;l++)p.push(s*p[l]-BigInt(l)*(N-BigInt(l)+1n)*p[l-1]);
 function score(j){
  let coeff=Array(L+1).fill(0n);coeff[0]=1n;
  for(let i=0;i<m;i++)for(let l=L;l>=(i<j?4:5);l--)coeff[l]-=coeff[l-(i<j?4:5)];
  return coeff.reduce((a,b,l)=>a+b*p[l]*(fall[L]/fall[l]),0n);
 }
 const d=(fall[L]/fall[5])*(p[4]*(N-4n)-p[5]);
 if(d!==(N-s)*Q(n-2*k+1,n-1)*(fall[L]/fall[5]))throw Error("adjacent identity");
 return Array.from({length:m+1},(_,j)=>score(j));
}
function scan(){
 let cases=0,profiles=0,finite=[],zeros=[];
 for(let h=23;h<=150;h++){
  const n0=Math.floor(h*h+2-Math.sqrt((2*h**4-2*h*h+3)/3));
  for(let n=n0-3;n<=n0+4;n++){
   const k=(n-h+1)/2;if(!Number.isInteger(k))continue;
   const q=Q(h,n-1);if(q%24n)throw Error("integer coefficient");
   if(!q)zeros.push([h,n]);
   for(let m=1;m<=7;m++){
    if((k-m-1)%2||n<=5*m)continue;
    const v=scores(n,k,m),mx=v.reduce((a,b)=>a>b?a:b),best=v.flatMap((x,j)=>x===mx?[j]:[]);
    const want=q>0n?[0]:q<0n?[m]:m===1?[0,1]:[m];
    if(String(best)!==String(want))finite.push([h,n,m,String(q),best]);
    cases++;profiles+=v.length;
   }
  }
 }
 let h=1n,v=0n,pell=0;
 for(let i=0;i<50;i++){
  const n=h*h+2n-2n*h*v;
  if(Q(h,n-1n)!==-3n||(n-h+1n)%2n!==1n)throw Error("Pell parity");
  [h,v]=[5n*h+12n*v,2n*h+5n*v];pell++;
 }
 return {cases,profiles,zeros,finite,pell};
}
console.log(scan());
```
