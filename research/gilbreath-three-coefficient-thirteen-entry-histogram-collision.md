# Thirteen entries can hide from three reset coefficients

The [smallest two-width collisions](https://github.com/eliottcassidy2000/math/blob/63e29318967da1c64599e7db8bc6782f027fa612/research/weil-gilbreath-smallest-two-width-reset-histogram-collisions.md) agree on C and J₁, but do not generally agree on J₂. The next coefficient also admits a compact exact collision. For any positive integer D, compare the following histograms, each of total size 13:
```
 Left:   one 3D, eight 8D, four 24D.
 Right:  two 4D, three 6D, eight 16D.
```
They agree on the leading coefficient C and the first two inverse-log corrections J₁ and J₂, and differ at J₃. Taking 33≤D≤38 puts all six widths in the specified 97–932 range. If every histogram count must be even, doubling provides an even-count example of size 26 on each side. No legal periodic-tape realization is claimed.

## A Prouhet cancellation that also preserves the number of rows

By the [triangular moment formula](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md), on abstract histograms with slope proportional to 1/w and fixed total count, equality through J₂ means matching Σ(count/w)(log w)^j for j=0,1,2. These are size-biased logarithmic moments; ordinary unweighted moments are not the reads.

Record 2- and 3-valuations of w/D as exponents of X,Y, and weight by 864 times signed multiplicity divided by the width at D=36, or equivalently by 24 times signed multiplicity divided by w/D. The resulting coefficients are [8,−12,−12,24,−12,4] for widths [3,4,6,8,16,24]. Divide by four, giving
```
 P(X,Y) = 2Y − 3X² − 3XY + 6X³ − 3X⁴ + X³Y
        = (X−1)² [(X+2)Y − 3X²].
```
Its order at (1,1) is three, so all exponent-moment equations of total degree at most two vanish. Separately P(2,3)=0, which is the equal-cardinality equation after undoing the reciprocal weighting. Along (X,Y)=(2^z,3^z), the coefficient of z³ is (log 2)²·log(27/32), nonzero. Multiplying widths by D only translates the log and rescales the positive weight, so the first difference stays at degree three. The identical lower moments mean the nonzero third moment is retained by J₃.

This shares the [narcissistic Prouhet wheel mechanism](https://github.com/eliottcassidy2000/math/commit/39d7ecfa336e945fa372f45ccd0ebd03d1857085) of repeated roots preserving moments. The important change is the additional evaluation at (2,3): preserving size after reciprocal weighting is not another vanishing derivative at (1,1).

## Exact circuit census on the 19 {2,3}-smooth widths

For widths in 97–932 having no prime factor other than 2 or 3, reducing to exponent moments is an equivalence, not merely sufficient. The ratio log 3/log 2 is irrational by unique factorization and is transcendental by the [Gelfond–Schneider theorem, as stated by Baker](https://www.cambridge.org/core/journals/mathematika/article/abs/linear-forms-in-the-logarithms-of-algebraic-numbers/55674A9E93007ADD34DCEDC12EA4FB4D). Therefore a rational homogeneous moment polynomial cannot vanish at these two logarithms unless all its coefficients vanish. This equivalence is **not** assumed for three or more prime logarithms.

A circuit means a minimally dependent set of width columns for the seven exact equations (total count and six weighted exponent moments). Its relation is unique up to scaling; the primitive integer relation has the smallest mass on that support. Exhausting supports gives:

| Support size | Circuits | Smallest one-side mass |
|---:|---:|---:|
| 5 | 4 | 125 |
| 6 | 7 | 13 |
| 7 | 672 | 21 |
| 8 | 66,598 | 17 |

The 13-entry witness at D=36 is the unique minimizing circuit up to sign on the smooth bank. This does not exhaust non-circuit integer combinations, other prime factors, or physical tapes. No relation on ≤4 distinct widths is possible even with arbitrary prime factors: the four functions 1,x,x²,e^x form a Chebyshev system on distinct real x=log w (Rolle first bounds the number of zeros of a nonzero linear combination), so their square evaluation matrix at four points is nonsingular. For fewer points, complete the interpolation to four.

## Replay

Rows are scaled by the least common width multiple; no logarithmic approximation is used. Integer elimination reduces each selected support to nullity one, and discards any relation with a zero coefficient. Every width relation returned is made primitive by dividing by its coefficient gcd.

```js
const W=[];for(let w=97;w<=932;w++){let t=w,a=0,b=0;while(t%2===0){a++;t/=2}while(t%3===0){b++;t/=3}if(t===1)W.push([w,a,b]);}
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){const t=a%b;a=b;b=t}return a;},lcm=(a,b)=>a/gcd(a,b)*b;
const L=W.reduce((s,[w])=>lcm(s,BigInt(w)),1n);
const M=W.map(([w,a,b])=>[L,BigInt(1),BigInt(a),BigInt(b),BigInt(a*a),BigInt(a*b),BigInt(b*b)].map((x,j)=>j?x*(L/BigInt(w)):x));
function circuit(J){
 const n=J.length,R=M[0].map((_,i)=>J.map(j=>M[j][i]));
 const P=[];let h=0;const clean=A=>{const g=A.reduce((s,x)=>gcd(s,x),0n);if(g>1n)for(let i=0;i<n;i++)A[i]/=g;};
 R.forEach(clean);
 for(let j=0;j<n;j++){
  const k=R.findIndex((r,i)=>i>=h&&r[j]);if(k<0)continue;
  [R[k],R[h]]=[R[h],R[k]];
  for(let i=0;i<R.length;i++)if(i!==h&&R[i][j]){const a=R[i][j],b=R[h][j],g=gcd(a,b);R[i]=R[i].map((x,l)=>x*(b/g)-R[h][l]*(a/g));clean(R[i]);}
  P.push(j);h++;
 }
 if(h!==n-1)return null;
 const k=J.findIndex((_,j)=>!P.includes(j));if(R.slice(0,h).some(r=>!r[k]))return null;
 const d=R.slice(0,h).reduce((s,r,i)=>lcm(s,r[P[i]]<0n?-r[P[i]]:r[P[i]]),1n), A=J.map(()=>d);
 for(let i=0;i<h;i++)A[P[i]]=-d*R[i][k]/R[i][P[i]];
 const g=A.reduce((s,x)=>gcd(s,x),0n);return A.map(x=>Number(x/g));
}
const S={};for(let n=5;n<=8;n++){
 let best=Infinity, wins=[],count=0;
 function go(J,s){if(J.length===n){
   const a=circuit(J);if(!a)return;count++;const m=a.reduce((t,x)=>t+Math.max(0,x),0);
   if(m<best){best=m;wins=[];}if(m===best)wins.push(J.map((j,i)=>[W[j][0],a[i]]));return;
 }
 for(let j=s;j<=W.length-(n-J.length);j++)go([...J,j],j+1);}
 go([],0);S[n]={best,wins,count};
}
const expected={5:[125,4],6:[13,7],7:[21,672],8:[17,66598]};
if(Object.keys(expected).some(n=>S[n].best!==expected[n][0]||S[n].count!==expected[n][1]))throw Error("circuit census");
console.log(S);
```
