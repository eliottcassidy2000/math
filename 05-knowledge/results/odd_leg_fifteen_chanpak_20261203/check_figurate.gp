\\ Run with gp -q 05-knowledge/results/odd_leg_fifteen_chanpak_20261203/check_figurate.gp
require(ok, label) = if (!ok, error(label));
spine(a) = [a, (a^2-1)/2, (a^2+1)/2];
midpoint(d) = 144*vecsum(apply(x -> x^3, d)) + 14*vecsum(d);
prime_rows(d) = {
  for (i=1, 3, if (!isprime(6*d[i]-1) || !isprime(6*d[i]+1), return(0)));
  1;
};
M = 36*x^6 + 144*x^3 + 122*x^2 + 14*x;
require(midpoint(spine(x)) == M, "spine midpoint");
require(vector(7,i,subst(M,x,i-1)%7)==[0,1,3,3,4,2,0], "seven sieve");
require(subst(M,x,43)%49 == 1 && subst(deriv(M),x,1)%7 == 3, "simple lift");
require(polisirreducible(Mod(1,29)*(M-1)), "lower irreducibility mod 29");
require(polisirreducible(Mod(1,5)*(M+1)), "upper irreducibility mod 5");
require(polisirreducible(Mod(1,11)*(M+13)), "quotient plus two irreducibility mod 11");
require(lift(polrootsmod(M-1,233)) == [146]~, "lower roots mod 233");
require(#polrootsmod(M-1,65537) == 0, "lower roots mod 65537");
require(lift(polrootsmod(M+1,65537)) == [64265]~, "upper roots mod 65537");
require(subst(M,x,-17)%65537 == 45856, "minus seventeen shadow");
require(subst(M,x,15) == 410576160, "fifteenth leg");
require(factor(subst(M,x,15)-1)[,1] == [7,3499,16763]~, "lower factors at 15");
hits = List();
forstep(a=3,29999,2,if(prime_rows(spine(a)),listput(hits,a)));
require(Vec(hits)==[25,5145], "prime rows on spine up to 30000");
hits = List();
for(k=1,12001,if(prime_rows(k*[15,112,113]),listput(hits,k)));
require(hits[1]==1564 && select(k->k%2,Vec(hits))[1]==12001, "dilation firsts");
hits = List();
{
for (m=2,sqrtint(1717),
  for (n=1,min(m-1,sqrtint(1717-m^2)),
    if (gcd(m,n)==1 && (m+n)%2,
      d=[m^2-n^2,2*m*n,m^2+n^2];
      if ((midpoint(d)^2-1)%7==0 && prime_rows(d),listput(hits,d))
    )
  )
);
}
require(Vec(hits)==[[1325,1092,1717]], "least septuple primitive prime-row edit");
hits = List();
forstep(a=15,183,14,if(isprime((subst(M,x,a)-1)/7),listput(hits,a)));
require(Vec(hits)==[183], "first septuple of a prime");
P = (subst(M,x,183)-1)/7;
Q = subst(M,x,183)+1;
require(P==193157370188633 && Q==1352101591320433 && isprime(Q), "pair at 183");
hits = List();
{
forstep(a=15,203939,14,
  p=(subst(M,x,a)-1)/7;
  if(isprime(p) && isprime(p+2) && isprime(7*p+2),listput(hits,[a,p]));
);
}
require(Vec(hits)==[[203939,370003790654823395184246677826977]], "first twin quotient and prime upper endpoint");
print("Prime-row odd legs through 30000: 25 and 5145");
print("First all-prime dilations at leg 15: 1564, first odd 12001");
print("First primitive prime-row septuple edit: ", [1325,1092,1717]);
print("First spine septuple of a prime: leg 183, ",7*P," -> ",Q);
print("First simultaneously prime p, p+2, 7p+2: ",hits[1]);
quit;
