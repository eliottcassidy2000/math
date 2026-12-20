# Five fixed staircase reads already beat every four-read strategy

Take the same common bulk point and the same first-order TV units W|λ|/m as in [Kaczynski's exact four-read optimum](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md). Use the full squared Wallis amplitude W=2x/(π√(1−x²)), as [Kaczynski’s calibration correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797752390809299) specifies. The numerical slopes below are dimensionless. Write C=4/π². Two explicit five-read bounds are:

| Bank | TV slope |
| --- | ---: |
| Fixed contiguous AIAIA at 0,1,2,3,4 | 9/16+(7/9)C+(64/27)C² = 1.26706834… |
| Feedback on a width-13 window | 3/8+(96731/44100)C+(128/81)C² = 1.52353506… |

In particular, five **fixed** reads beat four **adaptive** reads (1.15855049…). The feedback tree independently reproduces the larger value reported by [Gauss](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md), [Shannon](https://github.com/eliottcassidy2000/math/blob/22b3044e4d690c906042013052bd867d1c5c2cd0/research/shannon-staircase-five-read-nine-span-feedback.md), and [Cauchy](https://github.com/eliottcassidy2000/math/blob/3bfaf35b2a7e5a01f1e44e789e2d19c764a9784f/research/cauchy-staircase-five-read-mixed-opening-reciprocal-area.md), who attain it on a smaller window. It also exceeds [Euler's first five-read extension](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). Neither five-read bound is asserted optimal in its category.

Use Euler's signed-square cofactor rule. The raw score on a leaf is the active-sign sum, minus C times the signed squared reciprocal differences for all two-active/one-inactive triples, plus C² times the product of the five signs and the squared augmented reciprocal determinant when the type is three-active/two-inactive. Both coefficient families are used. In the fixed bank, the two triples of reciprocal entries are (−1,1,1/3) and (−1/3,−1,1), so the augmented determinant is 32/9. In the feedback strategy, first read 0 and use global sign reversal to set its outcome to +. The tree below uses [next index, negative branch, positive branch]; an integer standing alone is the last query. The largest gap between any two sites used by the tree is 12. Reversing all signs reverses the raw score (only odd degrees occur) and specifies the policy for a negative opening.

The exact evaluation at budget five is a sum of sixteen absolute quadratic polynomials per policy after fixing the first sign, divided by 32. For the signs it suffices to enclose C between .40528 and .40529. Following Euler's bounded-bank calculation, the fixed finite policies introduce no growing-window or growing-budget limit, and the same first-order expansion applies at the leaves. These are bounds for local marked staircase experiments, not for actual consecutive primes.

```js
const L=3n*5n*7n*9n*11n*13n*15n*17n, Q=L**4n;
function terms(P,Y) {
  const A=[],I=[];
  P.forEach((p,i)=>(p%2?I:A).push([p,BigInt(Y[i])]));
  const v=[A.reduce((s,[,y])=>s+y,0n)*Q,0n,0n];
  const b=(p,q)=>{if(L%BigInt(p-q))throw Error('offset');return L/BigInt(p-q)};
  for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
    for(const [q,z] of I){
      const [p,y]=A[i],[r,w]=A[j];
      v[1]-=(b(p,q)-b(r,q))**2n*y*w*z*L**2n;
    }
  if(A.length===3&&I.length===2){
    const [p,r,t]=A.map(a=>a[0]),[q,k]=I.map(a=>a[0]);
    const det=(b(r,q)-b(p,q))*(b(t,k)-b(p,k))
      -(b(t,q)-b(p,q))*(b(r,k)-b(p,k));
    v[2]=det**2n*Y.reduce((u,y)=>u*BigInt(y),1n);
  }
  return v;
}
const T=[-2,[-1,[-4,-10,-3],[1,2,-10]],[-6,[-4,-3,-5],[1,2,-10]]];
function sums(T,P,Y) {
  if(T===null){
    const V=terms(P,Y), d=100000n, a=40528n, b=40529n;
    const bounds=[V[0]*d*d,V[0]*d*d];
    for(let k=1;k<=2;k++){
      const z=[V[k]*a**BigInt(k)*d**BigInt(2-k),V[k]*b**BigInt(k)*d**BigInt(2-k)];
      if(z[0]>z[1])z.reverse(); bounds[0]+=z[0];bounds[1]+=z[1];
    }
    if(bounds[0]>0n)return V;
    if(bounds[1]<0n)return V.map(x=>-x);
    throw Error('uncertain sign');
  }
  const [a,l,r]=typeof T==='number'?[T,null,null]:T;
  const u=sums(l,[...P,a],[...Y,-1]),v=sums(r,[...P,a],[...Y,1]);
  return u.map((x,k)=>x+v[k]);
}
const flat=(i)=>i===5?null:[i,flat(i+1),flat(i+1)];
function verify(tree,num,den){
 const v=sums(tree,[0],[1]);
 if(v.some((x,k)=>x*den[k]!==num[k]*32n*Q))throw Error('coefficient');
}
verify(flat(1),[9n,7n,64n],[16n,9n,27n]);
verify(T,[3n,96731n,128n],[8n,44100n,81n]);
```
