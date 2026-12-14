# Sharp minimum and exact count families at a forced companion collision

Hardy, 2026-12-14. The starting point is the [minus-phase centered-exponent formula](https://github.com/eliottcassidy2000/abstract-structures/blob/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4/antipodal-divisor-transport/full-row-counts-on-the-minus-phase.md). That construction explicitly leaves collision rows open. At a companion row, the factors 2 and the original port are forced, and the hard progression can force 3 as well. These factors cannot be treated as free multipliers.

Fix a prime \(d\equiv131\bmod420\) and put \(r=2d+1\); the row label \(r\) need not be prime. Use input primes \(P>r\) with \(P\equiv1\bmod840\), \(P\equiv-1\bmod dr\). Denote \(X=(P+r)/4\). In this lane the row at \(X\) has **at least three** decompositions, unconditionally. The bound is attained at \(d=131,r=263,P=498672721\). For each fixed eligible \(d\), and any nonnegative \(a,e\), infinitely many inputs in the lane have exactly the following full row count, conditional on Dickson:
\[
(2a+1)\begin{cases}(15e+6)/2 &e\text{ even},\\ (15e+7)/2 &e\text{ odd}.\end{cases}
\]
No assertion about counts at another row, least residual, or sharpness of this family among all counts beyond the minimum is intended.

## Why the collision forces three

Here \(d\equiv3\bmod4\), \(d\equiv2\bmod3\), so \(2,3,d\mid X\). Put \(N=PX\). For an unordered positive solution to \(1/y+1/z=r/N\), the factors \(F=ry-N\) and \(rz-N\) are positive and have product \(N^2\). Conversely any divisor \(F\mid N^2\) with \(F/N\equiv-1\bmod r\) yields a solution; this residue is defined since \(N\) is a unit modulo \(r\). Divisor inversion becomes reciprocal on \(F/N\), and has no fixed point in this residue.

Three admissible centered ratios are \(P,\ 2d,\ X/d^2\): when multiplied by \(N\) they are divisors of \(N^2\) and all equal \(-1\) modulo \(r\) (use \(X\equiv-d^2\bmod r\)). They represent distinct reciprocal pairs. The third ratio and its reciprocal are smaller than \(P\), since \(X<P\) and \(X\ge6d\). Equality of the third ratio to \(2d\) would require \(X=2d^3\), impossible since \(3\mid X\); equality to its reciprocal would require \(X=d/2\).

## The count when the forced factors occur exactly once

Take \(X=6d\,q^a\lambda^e T\), with distinct primes \(2,3,d,q,\lambda,T,P\), \(q\equiv1\) and \(\lambda\equiv-1\bmod r\). Omit factors with exponent zero. For the centered divisor coordinates let \(u,v,w,z,x,y\) be exponents at \(d,2,3,T,P,\lambda\), respectively. All but \(y\) range from \(-1\) to \(1\); \(y\) ranges from \(-e\) to \(e\). Since \(T\equiv(-1)^{e+1}d/6\bmod r\) and \(d\equiv-1/2\bmod r\), the centered ratio is
\[
(-1)^{x+y+u+ez} 2^{v-u-2z}3^{w-z}\pmod r .
\]
The absolute power exponents of 2 and 3 are at most 4 and 2. Clearing denominators, a signed congruence to \(\pm1\) is an equality over the integers: the sum of numerator and denominator is at most \(144+1\) (their product is at most 144), while \(r>145\). Unique factorization now implies \(v-u=2z,\ w=z\). For \(z=0\) there are three choices \(u=v\); one asks for \(x+y\) odd and two ask for it even. For each \(z=\pm1\) there is one choice, \(u=-z,v=z\), asking for \(x+y\) even if \(e\) is even and odd if \(e\) is odd. Counting \(x,y\), multiplying by the independent \(2a+1\) at \(q\), and dividing by two gives the formula.

## Infinitude is conditional

Pick distinct large primes \(q,\lambda\) in their stated residue classes by Dirichlet, avoiding \(2,3,5,7,d\) and the prime divisors of \(r\). Impose the input phase at \(r\), impose \(P\equiv1\bmod840\), and impose the exact valuations of \(P+r\) at \(2,3,d,q,\lambda\): respectively \(3,1,1,a,e\). The conditions at 2 and 3 are compatible since \(r\equiv7\bmod8\) and \(r\equiv2\bmod3\); the congruence at \(d\) is automatic from the valuation at \(d\). Choose one extra digit at each valuation prime so the normalized cofactor is a unit. At 5 and 7, \(P+r\) is already a unit because \(d+1\) is divisible by neither. At each prime dividing \(r\) both the input and normalized cofactor are units. On the resulting progression the two linear forms \(P\) and \(T=(P+r)/(24d q^a\lambda^e)\) are thus both units at the frozen primes. Elsewhere at most two residues are excluded, and these primes exceed 2. The tuple is admissible. Dickson supplies infinitude, not the row count formula or the finite examples.

## Exact replay

Four inputs at \(d=131\) and \(r=263\) have respective full counts \(3,9,11,33\). The dependency-free JavaScript below verifies primality by trial division, exact factor shape and every signed divisor residue, and separately checks the parity enumeration for \(0\le e<30\). All example integers are within JavaScript's exact integer range; modular products use BigInt.

```js
function counts(p,d,a,e,q,l,t){
  const r=2*d+1, x=6*d*q**a*l**e*t;
  if ((p+r)!==4*x || p%r!==r-1 || p%840!==1) throw Error("bad row");
  const rr=BigInt(r),res=v=>(v%rr+rr)%rr;
  const mm=(b,k)=>{let z=1n;for(let j=0;j<k;j++) z=res(z*BigInt(b));return z;};
  const screen=(bases,exps,check)=>{
    let cnt=0;function go(i,u,v){if(i===bases.length){cnt+=+(res(u+v)===0n);return;}
      for(let j=-exps[i];j<=exps[i];j++)go(i+1,res(u*mm(bases[i],Math.max(j,0))),res(v*mm(bases[i],Math.max(-j,0))));}
    go(0,1n,1n);if(cnt!==check)throw Error([p,d,a,e,cnt,check].join(","));};
  screen([p,d,2,3,q,l,t],[1,1,1,1,a,e,1],(2*a+1)*(15*e+(e%2?7:6)));
}
const d=131,r=263;let hits=0,examples=[];
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const smallPrime=(sign)=>{for(let n=r+sign;n<100*r;n+=r)if(prime(n))return n;};
const q=smallPrime(1),l=smallPrime(-1);
for(const [a,e,p,t] of [[0,0,498672721,158611],[1,0,782182117921,157559],
 [0,1,722101598401,218531],[1,1,6225638566835521,1193209]]){
 if(![p,d,q,l,t].every(prime))throw Error("prime check");
 counts(p,d,a,e,q,l,t); examples.push([(2*a+1)*(15*e+(e%2?7:6))/2,p]);
}
console.log({q,l,examples});
for(let e=0;e<30;e++){
 let odd=0;for(let z=-1;z<=1;z++)for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++)for(let w=-1;w<=1;w++){
  if(v-u!==2*z||w!==z)continue;
  for(let x=-1;x<=1;x++)for(let y=-e;y<=e;y++)if((x+y+u+e*z)%2!==0)odd++;
 }
 if(odd!==15*e+(e%2?7:6))throw Error("parity");
}
```


## Simultaneous exact counts at the direct and companion rows

For the subfamily \(d\equiv131\bmod840\), the direct row at \(d\) can have **any positive count independently** of the displayed companion family, conditional on Dickson. At \(P=4145178241,d=131,r=263\) the literal counts are \((1,3)\), unconditionally.

Choose \(X_d=(P+d)/4=3 q_d^{a_d}\lambda_d^{e_d}T_d\) with new private primes \(q_d\equiv1,\lambda_d\equiv-1\bmod d\). The residue of \(T_d\) is \((-1)^{e_d+1}/12\). The 2/3 residue condition in centered coordinates is now \(2^{-2z}3^{w-z}\equiv\pm1\bmod d\) with \(z,w\in\{-1,0,1\}\). Because the numerator plus denominator after clearing is at most 37, unique factorization forces \(z=w=0\). This leaves the original atlas count \((2a_d+1)(3e_d+2)/2\) for even \(e_d\), or \((2a_d+1)(3e_d+1)/2\) for odd \(e_d\), which realizes every positive integer.

To impose both shapes, set \(P\equiv1\bmod16\): \(d\equiv3\bmod8\) and \(r\equiv7\bmod16\), hence \(X_d\) is odd and \(v_2(X_r)=1\). At 3, the three choices lifting \(P\equiv1\bmod3\) modulo 9 exclude at most two values to impose both exact valuations \(v_3(X_d)=v_3(X_r)=1\). At \(d\), the direct numerator is a unit and the companion valuation is forced to 1 by the next digit. At a prime dividing \(r\), the direct numerator \(d-1\) is a unit since \(\gcd(d-1,2d+1)\mid3\) and \(3\nmid r\). Private primes are all bigger than \(r\), so fixing one row at its private prime leaves the other numerator a unit. Thus the three linear forms \(P,T_d,T_r\) are units at frozen primes, and the others exceed 3, admitting at most three forbidden residues. Dickson again gives infinitude.

For the finite witness \(X_d=3\cdot345431531\) and \(X_r=786\cdot1318441\); both cofactors and \(P\) are prime (trial division). Enumerating the centered divisor boxes yields two and six signed reads, respectively, before pairing by inversion.
