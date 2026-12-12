# The normalized dyadic height ladder skips five outside the norm-one family

**Dec 12, 2026.** In the positive normalized rank-four model, let \(m>1\) be even and squarefree with every odd prime divisor \(1\bmod4\), \(t=\sqrt m\), and different \(\delta=2t\). The [slope classification](https://github.com/eliottcassidy2000/math/commit/22cd2b4aa81f81e5675c2639171de1a08a43b160) describes the allowed lattices and shows that norm one is possible exactly at \(m=c^2+1\). [Nemenyi's odd-norm and exact-three result](https://github.com/eliottcassidy2000/math/commit/b633d6af994191a34a16432eb5ad8e03ae661c0a) establishes an infinite subfamily with first rational numerator equal to one. Here we classify the full norm-three existence test outside the norm-one family, exclude norm five there, and exhibit a radicand with exact minimum seven.

## Setup and local unit tests

Write the numerators as \(x+yt,z+bt\), with denominator \(2t\). The squared trace norm \(N\) is
\[
   2mN=x^2+z^2+m(y^2+b^2).
\]
At any ramified prime both numerators must be units in their residue field: the first has to generate, and the second is its multiple by a unit slope. In particular \(x,z\) are odd. At odd split primes the first numerator must be a unit at both components; at odd inert primes the second must have at least one nonzero coefficient modulo the prime, since the residue field has basis \(1,t\). For the first numerator at an odd prime, a factor of \(x^2-my^2\) not dividing \(y\) is either split or ramified, so is forbidden. A common prime factor of \(x,y\) is allowed on the first sheet only if inert. Since \(m\equiv2\bmod8\), the norm identity modulo 8 gives \(y^2+b^2\equiv2N-1\bmod4\). Hence \(N\) is odd and exactly one of \(y,b\) is odd.

Conversely, if the local unit tests pass and \(N\) computed from the displayed identity is integral, the numerators lie in some allowed slope lattice: \(x+yt\) is a unit modulo the different, and
\[
 (x+yt)^2+(z+bt)^2=2mN+2t(xy+zb)\equiv0\bmod 2t
\]
gives the slope of square \(-1\). Thus the tests can treat the slope as an output rather than a separately searched variable.

## Exact norm-three test outside the norm-one family

For \(N=3\), the possible coefficient-square sums are 1 or 5 (the remaining squared odd coordinates are nonzero). If \(y=0\), then \(|b|=1\) and \(x^2+z^2=5m\). The first numerator \(r=x\) passes exactly when its prime factors are \(2,3\bmod5\): no prime other than 5 can divide both \(r\) and \(m\), and 5 cannot divide \(r\) either (the equality would force \(5\mid z,m\), violating ramified generation). For \(p\mid r\), \(m\equiv z^2/5\bmod p\); \((5/p)=-1\) is exactly the needed inertia. Conversely, that factor condition on \(r\) ensures \(\gcd(rz,m)=1\) by the equation and squarefreeness; the second numerator \(z\pm t\) passes every inert test.

If \(|y|=1\), the first norm is odd and none of its prime factors can be inert, so all-prime generation forces \(x^2-m=\pm1\). Its residue mod 8 makes it \(-1\). If \(|y|=2\), then \(|b|=1\), \(x^2+z^2=m\), and the first norm \(x^2-4m\) has magnitude greater than one. All of its odd prime factors are forbidden. These exhaust the nonrational first numerators.

Therefore for \(m\ne c^2+1\), norm three is possible **exactly** for a representation \(5m=r^2+s^2\) by odd integers with every prime factor of \(r\) congruent to 2 or 3 mod 5 (including \(r=\pm1\) with no factors). The first sheet is then necessarily rational; the second is \(s\pm t\). The relevant inert-prime filter is in \(\mathbb Q(\sqrt5)\), although the trace lattice being marked is in \(\mathbb Q(\sqrt m)\).

## Norm five gives no new radicand

Now \(y^2+b^2\in\{1,5,9\}\).

- If \(y=0, |b|=3\), the equation is \(x^2+z^2=m\). A prime divisor of \(x\) would split or ramify, so \(|x|=1\).
- If \(y=0, |b|=1\), the equation is \(x^2+z^2=9m\). The same split/ramified test rules out every prime of \(x\) except 3. If \(|x|=1\) the equation is impossible mod 3. Otherwise divide both numerators by 3; \(x_0^2+z_0^2=m\), and \(3\nmid m\). If \(3\mid x_0\), then \(m\equiv1\bmod3\) and 3 splits, so the original first numerator already fails. Thus \(|x|=3\) and \(m=z_0^2+1\).
- If \(|y|=1\), the first norm must be \(-1\) as before.
- If \(|y|=2\), \(|b|=1\) and \(x^2+z^2=5m\). The first norm must be \(+1\) by the split test and its mod-8 residue, hence \(z^2=m-1\).
- If \(|y|=3\), then \(b=0\) and \(x^2+z^2=m\). The first norm has magnitude greater than one and could have no prime factor other than 3. But \(3\mid x^2-9m\) would imply \(3\mid x\), \(3\nmid z\), hence \(m\equiv1\bmod3\). That makes 3 split, also impossible.

So norm five can occur only on the norm-one family. This is an exclusion in the normalized model and not a claim about all positive trace lattices beyond it.

## The first excluded radicand through 3000

For \(m=2258=2\cdot1129\), the possible positive first coordinates in a representation of \(5m\) are \(33,61,87,101\). They are disqualified by \(11,61,29,101\), respectively (each is \(1\) or \(4\bmod5\)). Also \(2257\) is not a square. Thus all-prime marks of norms \(1,2,3,4,5,6\) are impossible, including 6 by the same parity test. But \(73^2+155^2=13m\) and \(m\bmod73=68\) is a nonsquare (equivalently, by reciprocity \(73\bmod13=8\) is a nonsquare). The mark
\[
              (73,\ 155+t)/(2t)
\]
therefore passes every read and has norm seven. This gives an exact normalized minimum \(7\), not merely failure of the first norm-three construction.

## Replay

Checks 166 admissible squarefree radicands through 3000, 18,320 low-norm numerator templates, all 451 rational norm-three witnesses, and the norm-seven example.

```js
function factors(n){const p=[];for(let i=2;i*i<=n;i++)if(n%i===0){p.push(i);while(n%i===0)n/=i;}if(n>1)p.push(n);return p;}
const sf=n=>factors(n).every(p=>n%(p*p));
const admiss=m=>sf(m)&&factors(m).every(p=>p===2||p%4===1);
const sq=x=>x>=0&&Math.floor(Math.sqrt(x))**2===x;
const okR=r=>factors(Math.abs(r)).every(p=>p%5===2||p%5===3);
const check=x=>{if(!x)throw Error("failed");};
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
const residue=(m,p)=>{for(let a=0;a<p;a++)if(a*a%p===m%p)return true;return false;};
let fields=0,vec=0,certs=0,first=[],excluded=[];
for(let m=2;m<=3000;m+=2)if(admiss(m)){
 fields++;
 let all=Array(6).fill(0), rational=[];
 for(let y=-3;y<=3;y++)for(let b=-3;b<=3;b++)
 for(let x=1;x*x<=10*m;x+=2){
  for(let n=1;n<=5;n++){
   const Z=2*m*n-x*x-m*(y*y+b*b);if(!sq(Z))continue;
   const z=Math.sqrt(Z);if(z%2===0)continue;vec++;
   const q=x*x-m*y*y;
   if(gcd(x,m)>1||gcd(z,m)>1)continue;
   // A left split read is a unit iff its norm is not divisible by p.
   const lgen=factors(Math.abs(q)).every(p=>!residue(m,p));
   if(!lgen)continue;
   // At an odd inert prime the second read fails only if p divides both z and b.
   if(gcd(z,b)>1&&factors(gcd(z,b)).some(p=>{
    for(let a=1;a<p;a++)if(a*a%p===m%p)return false;
    return true;
   }))continue;
   if((x*x+z*z+m*(y*y+b*b))%(2*m)!==0)continue;
   all[n]++;
   if(n===3&&y===0){check(b*b===1&&okR(x));rational.push(x);}
  }
 }
 const cert=Array.from({length:Math.ceil(Math.sqrt(5*m)/2)},(_,i)=>2*i+1)
  .filter(r=>5*m>r*r&&sq(5*m-r*r)&&okR(r));
 certs+=cert.length;
 check([...new Set(rational)].join(",")===cert.join(","));
 check(Boolean(all[1])===sq(m-1)&&all[2]===0&&all[4]===0);
 if(!sq(m-1)){check(Boolean(all[3])===Boolean(cert.length));check(all[5]===0);if(!all[3])excluded.push(m);}
 if(first.length<18)first.push([m,all[1]?1:all[3]?3:">3",cert]);
}
check(excluded[0]===2258&&73**2+155**2===13*2258&&!residue(2258,73));
console.log({fields,vec,certs,excluded});
```
