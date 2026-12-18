# A 20,335,557-digit height exclusion at exponent 182

For the [two exact signed-ideal targets](https://github.com/eliottcassidy2000/math/blob/3becfbff8cb8623fd4d8db14ab00937b68d2373c/research/riemann-collatz-182-two-ideal-targets-positive-sign.md) after the 146 exclusion, a witness to the square-mark word must start at an integer of at least **20,335,557 decimal digits**. The exact continued-fraction scan takes 20,000,000 quotients in each of the four oriented targets. It finds no possible generator even before the marking pins. This is a finite height exclusion, not a principality decision or an all-height proof.

Use the same [small-norm continued-fraction identity as Cauchy’s 146 replay](https://github.com/eliottcassidy2000/math/blob/b6e22fddb410dc022664b7f716091c89d87b0edd/research/cauchy-collatz-146-continued-fraction-2540384-digit-seed-floor.md). For X,Y>0 with X²−DY²=N, let P be the odd representative of the relevant signed root and c=(X−PY)/N. Then c+2Y(P−√D)/(2N)=1/(X+Y√D). The approximant −c/(2Y) is reduced since any common divisor divides X+Y√D in the maximal order and its square would divide N. The error is smaller than 1/(2(2Y)²), since X+Y√D>4Y, so this is an ordinary convergent. The norm of the convergent residual telescopes to ±Q_next/(−2N), where Q_next is the next complete quotient's denominator. Since the residual norm is 1/N, a witness requires |Q_next|=2.

Multiplying the 32-step continuant floors yields binary exponents 33,777,740, 33,780,306, 33,776,630 and 33,788,824 for the four reads in the program's order. The floor in every case is an integer bound on the denominator even if the entrance denominator ratio is unknown, because every partial quotient is positive. Thus 2Y≥2^33,776,630 and x0=(16Y²−9)/63 > Y²/4 ≥ 2^67,553,256. The exact integer comparison 2^28738>10^8651 and multiplication 67,553,256·8651≥20,335,556·28738 give the claimed decimal floor.

## Exact GMP replay

Compile with `g++ -O3 -std=c++17 replay.cpp -lgmpxx -lgmp`. Expected final column: `33777740 33780306 33776630 33788824`.

```cpp
#include <gmpxx.h>
#include <iostream>
int main(int argc,char**argv){
  long T=argc>1?std::stol(argv[1]):20000000;
  mpz_class D=((mpz_class(1)<<182)+3)/7,N=(47*D+16)/9;
  mpz_class root; mpz_sqrt(root.get_mpz_t(),D.get_mpz_t());
  const char* rs[]={"3716985759021911343778125175106486258790955007071357781","3557021092442532801252879632929426868580457441738048206"};
  for(int j=0;j<2;j++)for(int sign:{1,-1}){
    mpz_class p=sign*mpz_class(rs[j]),q=-2*N,a,np,tmp,q1;
    if(mpz_even_p(p.get_mpz_t()))p+=N;
    mpz_class k0=0,k1=1,kk;
    long bits=0, chunk=0;
    for(long i=0;i<T;i++){
      if(i>0 && (q==2 || q==-2)){std::cout<<"hit "<<j<<" "<<sign<<" "<<i<<" "<<p<<" "<<q<<"\n";return 1;}
      tmp=p+root;
      if(q<0)tmp++;
      mpz_fdiv_q(a.get_mpz_t(),tmp.get_mpz_t(),q.get_mpz_t());
      if(i>0){
        if(a<1)return 2;
        kk=a*k1+k0; mpz_swap(k0.get_mpz_t(),k1.get_mpz_t()); mpz_swap(k1.get_mpz_t(),kk.get_mpz_t());
        chunk++;
        if(chunk==32 || i==T-1){bits+=mpz_sizeinbase(k1.get_mpz_t(),2)-1;k0=0;k1=1;chunk=0;}
      }
      np=a*q-p; tmp=D-np*np;
      if(!mpz_divisible_p(tmp.get_mpz_t(),q.get_mpz_t()))return 3;
      mpz_divexact(q1.get_mpz_t(),tmp.get_mpz_t(),q.get_mpz_t());
      mpz_swap(p.get_mpz_t(),np.get_mpz_t()); mpz_swap(q.get_mpz_t(),q1.get_mpz_t());
    }
    if(q==2 || q==-2){std::cout<<"last hit\n";return 4;}
    std::cout<<j<<" "<<sign<<" "<<bits<<"\n"<<std::flush;
  }
}
```
