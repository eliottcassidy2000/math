# Hexagonal Farey cycles: exact exclusion through norm 14,571,184,380,640

Extend the [fixed-gap divisor reduction](https://github.com/eliottcassidy2000/math/blob/cb977979ceeb38b3260ed52e1fdda79cacfebd80/research/riemann-hexagonal-farey-gap-divisor-cycle-cutoff.md) with a proven-prime PARI factorization for every even (0≤g≤500,000). The only surviving maximum fork is the central one ((g,d,k,l,A,B,C,H)=(0,1,2,2,3,1,1,7)). This excludes every noncentral cycle through the stated norm: any further fork has (g≥500002) and (A>(3+2√2)g²).

The two inexpensive skips are necessary conditions from the exact equations. Write z=L/d, L=4g⁴+3. First require d²<5L for H>0. When 4|g, s≡g mod 4 implies d²≡1 mod 16, hence d≡±1 mod 8. Finally (4(C−A)=d+2g²−3z+2sg); C<A requires d+2g²<3z. Discarding only these already-impossible candidates cannot hide a fork.

Exact final cutoff: (3·500002²+\operatorname{isqrt}(8·500002^4)=14571184380640). This is a finite result using the positive branch, not an all-height theorem.

```gp
default(parisizemax,128000000);
default(factor_proven,1);
count=0;
{
forstep(g=0,500000,2,
  L=4*g^4+3;
  ds=divisors(L);
  for(j=1,#ds,
    d=ds[j];
    if(d^2>=5*L,break);
    z=L/d; h=(5*z-d)/2;
    if(g%4==0 && d%8!=1 && d%8!=7,next);
    if(d+2*g^2>=3*z,next);
    if(!issquare(9*g^2+d+5*z,&s),next);
    k=(s-g)/2; l=(s+g)/2;
    if(k<=0 || k%2 || l%2 || k%3==0 || l%3==0,next);
    A=g^2+z; B=k^2-A; E=l^2-A;
    if(B>0 && B<=E && E<A,
      print([g,d,k,l,A,B,E,h]); count++;
    );
  );
  if(g%50000==0,print("checked ",g," ",count));
)
}
quit;
```
