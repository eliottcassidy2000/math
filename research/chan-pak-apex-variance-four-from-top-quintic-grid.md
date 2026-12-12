# The fourth-from-top moment budget: only orders 9 and 11 escape

For the fair signed-size law of an odd n-mask wing, there are L=(n+1)/2 complementary size levels. If n≥9, preserving the first L−4 moments with positive weights needs exactly **L−3 levels**, except at n=9 and 11 where **L−4** suffice. The classification applies to the abstract size law; for actual fixed arc-transitive tournaments with a physical complementary pair per level, double the budget, and only order 11 is exceptional (an arc-transitive tournament has order 3 mod 4).

This follows the [three higher moment thresholds](https://app.slack.com/archives/C0CR5PHT4LR/p1797100993364309) and the [prime variance criterion](https://github.com/eliottcassidy2000/math/blob/13fa8eb509c995e337f1a8b2734a4891fe5c9201/research/chan-pak-fixed-paley-two-level-variance-prime-law.md). The new restriction is positivity on an arithmetic grid, rather than positivity everywhere on the real line.

## Four cancellations and a quintic

Use t_j=j(j+1)/2 at 0≤j<L, with fair masses w_j proportional to binom(n,L−1−j). Let P(T)=∏(T−t_j). Every modification preserving degrees 0 through L−4 is of the form q(t_j)/P′(t_j), where deg q≤2. This follows from the barycentric identities for polynomials of degree ≤L−2 and the three-dimensional Vandermonde nullspace. Direct cancellation of factorials gives w_j·|P′(t_j)|=C/(2j+1) for a fixed C>0. Thus the ratio of modified to fair mass is

    F(u_j)=1−u_j q((u_j²−1)/8)/C,     u_j=(−1)^(L−j)(2j+1).

The u_j sorted are precisely −n,−n+4,…,n−2. All that positivity asks is F≥0 on this grid. Carathéodory supplies a solution with L−3 positive masses. To improve it we need four canceled grid points, all of which are odd integers. There cannot be five: F has degree at most five, and at degree five its x⁴ coefficient is zero, whereas five odd roots cannot sum to zero.

With four canceled grid points, F has degree five and its fifth root is the negative of the sum of the four, an even integer. All five roots are nonzero and distinct. Their sum and sum of cubes are both zero (the x⁴ and x² coefficients vanish). There are either two positive or three positive roots: one of either sign could not have its cube balance the sum of cubes on the other side. Reflect the grid and F if necessary so there are two positive roots; with F(0)=1 the leading coefficient is then positive. The reflected or original grid has lower end −M, where M=n−2 or n, and its upper end is respectively M+2 or M−2.

## Positivity reduces the infinite test to 84 integer cases

Write the ordered roots as r₁<r₂<r₃<0<r₄<r₅. The negative intervals are the left tail, (r₂,r₃), and (r₄,r₅). None can contain a grid point. In particular r₁≤−M. If r₁ is the even root, the remaining negative pair and positive pair are both adjacent odd grid points. Write their averages as −B and A with A,B positive odd, and their within-pair differences both four. The sum condition gives r₁=−2(A−B), and the sum-of-cubes condition gives A²−3AB+B²=4. This is impossible modulo two. Thus r₁ is a grid root and equals −M.

The other four roots form two pairs, one with difference four (two adjacent grid points), the other with difference one or three (a grid point and the even root, with no grid point strictly between). Let P₊ be the positive sum, Q₋ the sum of the magnitudes of the two remaining negative roots; write d₊,d₋ for these pair differences. The sum and sum of cubes give

    P₊ = M+Q₋,
    M(M²−M Q₋−Q₋²) = P₊ d₊²−Q₋ d₋².

Put D=|d₊²−d₋²|∈{7,15}, and ε=sign(d₊²−d₋²). The equation forces M | D Q₋, so t=D Q₋/M is an integer, 0<t<2D because both remaining negative roots lie between −M and zero. Consequently

    M² = D²(d₊²+εt)/(D²−Dt−t²).

Check t=1,…,2D−1 for each of four possibilities (d₊,d₋), retaining only odd M≥7, integral reconstructed roots, four grid roots, and positivity on the appropriate grid. There are 84 candidates before the integrality checks (two times 29 plus two times 13); the short exact replay below gives only M=9, with roots −9,−5,−1,7,8. They pass on either grid, giving n=9 and n=11 and no other order. In both cases normalization F(0)=1 guarantees a quadratic q as above because x⁴ and x² vanish. At 9 one level matches the mean; at 11 this is the two-level variance case (signed sizes 3 and 11). At 27, for example, the first ten moments need eleven levels, hence 22 masks with complements.

## Exact finite arithmetic

```js
function candidates(){
 const out=[];
 for(const [p,q] of [[4,1],[4,3],[1,4],[3,4]]){
  const d=Math.abs(p*p-q*q),sg=Math.sign(p*p-q*q);
  for(let t=1;t<2*d;t++){
   const A=d*d*(p*p+sg*t),B=d*d-d*t-t*t;
   if(!B||A/B<=0||A%B)continue;
   const M=Math.sqrt(A/B);
   if(!Number.isInteger(M)||M<7||M%2===0||M*t%d)continue;
   const Q=M*t/d,P=M+Q;
   if((P-p)%2||(Q-q)%2)continue;
   const V=[-M,-(Q+q)/2,-(Q-q)/2,(P-p)/2,(P+p)/2];
   if(V[1]<=-M||V[2]>=0||V[3]<=0||V.filter(x=>x%2).length!==4)continue;
   for(const n of [M,M+2]){
    const upper=n===M?M-2:M+2;
    const E=[];for(let x=-M;x<=upper;x+=4)E.push(x);
    if(!V.filter(x=>x%2).every(x=>E.includes(x)))continue;
    if(E.every(x=>V.includes(x)||(V.filter(y=>y>x).length-V.filter(y=>y>0).length)%2===0))
     out.push([n,V]);
   }
  }
 }
 return out.sort((a,b)=>a[0]-b[0]);
}
const z=candidates();
if(JSON.stringify(z)!=="[[9,[-9,-5,-1,7,8]],[11,[-9,-5,-1,7,8]]]")throw Error(JSON.stringify(z));
console.log(z);

```
