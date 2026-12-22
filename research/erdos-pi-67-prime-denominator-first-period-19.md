# Rational 6/7 decimal clocks: first nonconstant prime-denominator period is 19
2026-12-22. Exact arithmetic classification of the initial period range, plus a prime-denominator grid exclusion. The requested statement about pi remains open.

Riemann's subgroup-packet condition and Euclid's joint 7x11 obstruction motivate this more specific rational-target test. Weil's geometric-sum grid theorem gives a related family for composite denominators. Three fresh archive inputs:
* [October prime-parameter repunit/perfect-source theorem](https://github.com/eliottcassidy2000/math/commit/9603930f6333aa8f15c694457564c3d339e431e6): compare the prime exponent and the factorization of its sole repunit candidate, without conflating their counts.
* [September repunit fixed-point and rotation dictionary](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470): rotating the physical digits is multiplication by the base modulo the repunit carrier.
* [Order-19 Gewirtz sign symmetry](https://github.com/eliottcassidy2000/math/commit/999ee16dc8ddee70e92c037be094abefa2342c08): a cyclic group can strongly constrain jointly marked rows through its frequency spaces. The 19 here is an independent numerical echo, not a claimed equivalence.

## 1. Prime order packet constraints
For reduced p/q with prime q not 2,5, decimal period t=ord_q(10). Suppose all cyclic digits are 6 or7. All orbit residues divided by q lie in [2/3,7/9]. If a prime ell divides t, then a subgroup of ell successive rotations by t/ell has geometric sum zero mod q (order ell, nontrivial denominator invertible). Its ell scaled residues must sum to an integer. At ell=2 and5 their allowed interval contains no integer; ell=3 can only attain its lower endpoint, implying a constant word. Thus for a nonconstant word gcd(t,30)=1. For ell=7 or11 the integer packet sums are necessarily 5 or8; subtracting 2ell/3 and using absence of carries in these constant single-state packets gives exactly 3 or6 sevens per respective packet. If 77 divides t, the two incidence counts conflict on the joint 7x11 grid (33 vs42 sevens), so 77 cannot divide t. This recovers the peer arithmetic obstruction.

An additional general prime-field bound: for any such orbit H of t residues, all e^(2pi i r/q) lie in an arc of width 2pi/9, so the modulus of their sum is >=t cos(pi/9). Expanding the indicator of a coset of <10> in multiplicative characters gives a Gauss-sum upper bound sqrt(q): the trivial character contributes -1, nontrivial characters have magnitude sqrt(q), and the expansion averages over their annihilator. Hence t<=sqrt(q)/cos(pi/9). This is a uniform restriction on the complete rational orbit, not on an arbitrary short restricted prefix.

## 2. Exact first period
The only possible nonconstant periods below 19 surviving gcd(t,30)=1 are 7,11,13,17. Let R_t=(10^t-1)/9. A period-t word has integer numerator N=6R_t+sum_{i in S}10^i over denominator 9R_t. For prime q with order exactly t, q divides R_t and q differs from 3, so N is divisible by 9 and s=|S| satisfies s≡3t mod9. Enumerate these subsets and check N mod ((10^t-1)/q). Exact results:

| t | prime factors of R_t | words after digit sum | prime-denominator hits |
|---:|---|---:|---:|
|7|239,4649|35|0|
|11|21649,513239|462|0|
|13|53,79,265371653|299|0|
|17|2071723,5363222357|12512|0|
|19|1111111111111111111|51357|51357|

R_19 is prime. Its minus one factors as 2*3^2*5*7*11*13*19*37*52579*333667; witness a=3 has a^(q-1)=1 mod q and gcd(a^((q-1)/p)-1,q)=1 for each listed prime divisor p. This is a Lucas/Pocklington certificate (small factors can be trial-divided). Therefore at period19 every nineteen-bit word with either 3 or12 sevens has reduced denominator R_19 (969 and 50,388 choices respectively). Distinct words give distinct rational starting phases, all nonconstant with prime period19. The total is 51,357, or 2,703 cyclic orbits of length19.

So the first nonconstant purely periodic 6/7 decimal with a prime denominator has period exactly19. This is not a claim that its denominator is the least possible over every longer period.

## 3. Independent finite denominator scan
For any prime q<=10^7 other than 2,5, use eight-digit Cantor cylinders. A prefix integer A of eight digits has possible tail interval [(9A+6)/(9*10^8),(9A+7)/(9*10^8)]. Enumerate all p/q in these 256 intervals by exact integer cross multiplication, then follow x->10x mod q until it leaves [2q/3,7q/9] or returns to p. Scan of 664,577 prime denominators, 879,618 candidate fractions, maximum 19 orbit checks per candidate, gave exactly one hit: 2/3. This certifies no nonconstant prime denominator <=10^7, regardless of period length.

Replay:
```python
from itertools import combinations
from math import gcd,comb
Q={7:[239,4649],11:[21649,513239],13:[53,79,265371653],
17:[2071723,5363222357],19:[1111111111111111111]}
for t,qs in Q.items():
    D=10**t-1; R=D//9; words=hits=0
    for s in range(t+1):
        if (6*t+s)%9: continue
        words+=comb(t,s)
        for pos in combinations(range(t),s):
            N=6*R+sum(10**i for i in pos)
            hits+=sum(N%(D//q)==0 and gcd(N//(D//q),q)==1 for q in qs)
    print(t,words,hits)
```

Finite denominator replay (C++, all quantities fit 64 bits at this cutoff):
```cpp
#include <bits/stdc++.h>
using namespace std;
int main(){
 const int N=10000000,K=8; const uint64_t scale=900000000;
 vector<bool> isp(N+1,true); isp[0]=isp[1]=false;
 for(int p=2;p*(long long)p<=N;p++) if(isp[p])
    for(int j=p*p;j<=N;j+=p) isp[j]=false;
 vector<uint64_t>A{0};
 for(int i=0;i<K;i++){vector<uint64_t>B;for(auto x:A){
    B.push_back(10*x+6);B.push_back(10*x+7);}A=B;}
 uint64_t candidates=0,primes=0,maxsteps=0; vector<pair<int,int>>holds;
 for(int q=3;q<=N;q++)if(isp[q]&&q!=5){primes++;
   for(auto a:A){uint64_t l=(q*(9*a+6)+scale-1)/scale,r=q*(9*a+7)/scale;
    for(uint64_t p=l;p<=r;p++){candidates++;uint64_t x=p,steps=0;bool ok=true;
     do{steps++;if(3*x<2*(uint64_t)q||9*x>7*(uint64_t)q){ok=false;break;}
       x=(10*x)%q;}while(x!=p);
     maxsteps=max(maxsteps,steps);if(ok)holds.push_back({p,q});
 }}}
 cout<<primes<<" "<<candidates<<" "<<maxsteps<<" "<<holds.size()<<"\n";
 for(auto z:holds)cout<<z.first<<"/"<<z.second<<"\n";
}
```

## 4. Conditional pi-specific target
A rational with pure period t whose period is not wholly 6/7 is at distance at least (2/9)10^(-t) from the 6/7 Cantor set: at the first position within one period where the decimal digits cannot match a Cantor point, each Cantor cell has its subsequent tail in [2/3,7/9], separated from its outside boundary by at least 2/9 of a last-digit unit. If a hypothetical pi tail starts after N digits, shift any sufficiently good rational approximant p/q to that same coordinate. For q coprime to 10 its period is unchanged up to rotation. If infinitely many prime-denominator approximants p/q satisfy |pi-p/q|<=q^-2, with orders t ruled out above and 2 log_10(q)-t -> infinity, the separation contradicts the tail for any fixed N. This identifies a concrete short-order rational-approximation target; no such family of pi approximants is presently established. For arbitrary q the conditional criterion extends whenever a geometric-sum obstruction or full-period exclusion is independently certified.

The finite first-period classification, subgroup-sum restrictions and Fourier bound complement the earlier all-degree Mahler no-go and lacunary separation target without claiming decimal normality.
