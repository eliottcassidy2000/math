# The exact genus threshold for the all-orbit Paley anchor

Fix an odd prime power q and a named rational projective point P. Draw a uniform reduced rational branch divisor on the projective line of degree 2g+2, and let a be the Frobenius trace of either quadratic twist of the double cover. Write M_in and M_out for the conditional mean of a² given P is in or out of the branch divisor. Then
```
M_out − M_in = 1 − (1+g(q²−1))/q^(2g).
```
This is zero in genus zero and one, and strictly positive in every higher genus. In genus two the defect is (1−q^−2)², e.g. 64/81 at q=3. More generally it is the probability of at least two successes in g independent Bernoulli draws of probability 1−q^−2; this is a numerical identity, not an independence statement about branch orbits. So the equality of the two second moments in the [elliptic Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) is genuinely exceptional. This is an all-orbit extension of the [separate split-only anchored moment law](https://github.com/eliottcassidy2000/abstract-structures/blob/f24dd5f0720ed51e36b0c45a33f623c57d3b5b5d/abstract-concepts/hyperelliptic-paley-anchored-moment-law.md).

## Proof

Move P to infinity. Set m=g+1 and n=2m. The monic squarefree polynomial model has degree n−1 inside and n outside, with infinity contributor 0 or +1 respectively. This twist choice does not change a². At finite x use the sign h(x)=χ(f(x)), where χ(0)=0. Degrees d≥2 have N_d=q^(d−1)(q−1) polynomials.

The diagonal sum for either degree is [u^d](1−qu²)/((1−qu)(1+u)), from the squarefree Euler product with one prescribed linear prime excluded. It equals (q−1)(q^d−(−1)^d)/(q+1) for d≥1. For the off-diagonal sum at distinct x,y, expand the squarefree indicator by Möbius inversion f=D²b, excluding D divisible by X−x or X−y. For deg b≥2, independent interpolation of b(x),b(y) gives zero. For degree n, only b=1 remains: the sum is [u^m](1−qu)/(1−u)^2 = 1−(q−1)m. For degree n−1, b must be monic linear: the sum over b is −1 because χ((x+c)(y+c)) sums to −1 over c. The coefficient is therefore −[u^(m−1)](1−qu)/(1−u)^2 = (q−1)m−q for m≥2. The degree-n first moment at a finite site is [u^m](1−qu)/(1−u)=1−q: all terms with b of degree at least one cancel. In particular the mean trace under the split-infinity convention is −1+q^(−2g).

Dividing by the relevant N_d, and summing q diagonal and q(q−1) ordered off-diagonal entries gives the finite part. Add 1 and twice the sum of the finite means in degree n. For m≥2, the contribution of the changed diagonal is −q^(2−n); the combined off-diagonal and infinity contribution is 1+q^(2−n)[q²−1−(q²−1)m]. Together these give 1−q^(2−n)[1+(m−1)(q²−1)]. For m=1 both covers are genus-zero smooth conics with q+1 points. The formula includes this case. Positivity for g≥2 follows from the binomial expansion of (1+(q²−1))^g.

The signs used here are the Frobenius-orbit norm reads on the projective character boards. For extension boards where the character relation is symmetric, use the signed two-shore relation, not ordinary Paley tournament arrows. The computation is local, over branch divisors rather than isomorphism classes, and has no BSD rank conclusion.

## Replay

Integer enumeration verifies the gap at q=3,5,7 and g=0,1,2:
```js
for(const q of [3,5,7])for(const n of [2,4,6]){
  const mod=x=>(x%q+q)%q,chi=Array(q).fill(-1);chi[0]=0;for(let a=1;a<q;a++)chi[a*a%q]=1;
  const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
  const rem=(a,b)=>{a=a.slice();let inv=1;while(inv*b.at(-1)%q!==1)inv++;
    while(a.length>=b.length){const d=a.length-b.length,c=a.at(-1)*inv%q;
      for(let i=0;i<b.length;i++)a[d+i]=mod(a[d+i]-c*b[i]);trim(a);}return a;};
  const count=d=>{let N=0,T=0;
    for(let mask=0;mask<q**d;mask++){let m=mask,f=[];for(let i=0;i<d;i++){f.push(m%q);m=Math.floor(m/q);}f.push(1);
      let a=f,b=trim(f.slice(1).map((c,i)=>c*(i+1)%q));while(b.length)[a,b]=[b,rem(a,b)];
      if(a.length!==1)continue;N++;let t=d%2?0:1;
      for(let x=0;x<q;x++)t+=chi[f.reduceRight((v,c)=>(v*x+c)%q,0)];T+=t*t;
    }return [N,T];};
  const [A,B]=count(n-1),[C,D]=count(n),Q=BigInt(q),den=Q**BigInt(n-2),m=BigInt(n/2);
  if((BigInt(D)*BigInt(A)-BigInt(B)*BigInt(C))*den !== BigInt(A)*BigInt(C)*(den-1n-(m-1n)*(Q*Q-1n)))throw Error("gap");
  console.log(q,n,A,B,C,D);
}
```
