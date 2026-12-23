# Exhaustive coefficient-stopping equality through 20,000 odd steps (183)

Manifest only: 000183-clique-counting-beats-matrix-product, tree e4618049ea3134d0c3719db895b81490d79b66d6. Independent exact computation. [175](https://github.com/eliottcassidy2000/math/commit/b691f8e51e5fe50dcadece37cb521442b2b865e9) gives the sharp formal maximum carry at a first coefficient crossing; use it to certify a FINITE family of Terras' coefficient stopping time conjecture (see Lagarias' [annotated bibliography](https://arxiv.org/abs/math/0309224)).

The result: for EVERY positive integer x>1, if its first coefficient crossing contains at most 20,000 odd shortcut steps, then that crossing actually falls below x. This extends much farther in coefficient-word space than simply checking trajectories up to a fixed starting value: arbitrarily large starts are covered by the exact carry envelope. The claim is restricted to this odd-count horizon.

## Exact envelope
For h>=1 put p=3^h, L=bit_length(p), C_h=3 C_(h-1)+2^floor(log2(3^(h-1))), C_0=0. This is the maximal carry from 175. A failed descent must have
   x <= floor(C_h/(2^L-p)).
Exact integer arithmetic for 1<=h<=20000 yields global maximum 206,178,386 at h=15,601. For even starts the first step already descends. Thus ALL possible failures in the target family lie among odd x in [3,206178386]. The following exhaustive replay tests each of them at its actual first coefficient crossing. It needs no exponential parity-word enumeration and no assumption of convergence.

## Verified result
- Odd starts checked: 103,089,192.
- Failures: 0; escaped horizon: 0; 64-bit arithmetic overflow: 0.
- Largest odd count: 237; largest coefficient stopping time: 376 shortcut steps, attained at seed 63,728,127.
- Largest encountered orbit value before first coefficient crossing: 1,638,950,788,059,290.
- Every larger x whose first coefficient crossing has at most H odds is certified by the envelope. Equality between coefficient and classical dropping time follows because no proper prefix has coefficient<1 and all affine additions are nonnegative.

## Standalone replay
Python (arbitrary precision) builds the exact bound and crossing table:
```python
H=20000
p=1; c=0; maxb=0; bh=0; L=[1]
for h in range(1,H+1):
    t=p.bit_length()-1
    c=3*c+(1<<t)
    p*=3
    L.append(p.bit_length())
    b=c//((1<<L[-1])-p)
    if b>maxb: maxb,bh=b,h
with open('coeff_bound.txt','w') as f:
    print(H,maxb,bh,file=f)
    print(*L,file=f)
```
Then compile this with C++17, e.g. g++ -O3 -std=c++17 replay.cpp -o replay:
```cpp
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdint>
#include <limits>
using namespace std;
int main(){
 ifstream in("coeff_bound.txt");
 int H,bh; uint64_t bound; in>>H>>bound>>bh;
 vector<int>L(H+1);for(int &n:L)in>>n;if(!in)return 2;
 cout<<"H "<<H<<" B "<<bound<<" argmax "<<bh<<endl;
 uint64_t checked=0,fail=0,escaped=0,overflow=0,maxt=0,maxh=0,maxy=0,maxtx=0;
 for(uint64_t x=3;x<=bound;x+=2){
   uint64_t y=x;int h=0,t=0;
   for(;;){
     if(y&1){
       if(y>(numeric_limits<uint64_t>::max()-1)/3){overflow++;break;}
       y=(3*y+1)/2;++h;
     } else y/=2;
     ++t;if(y>maxy)maxy=y;
     if(h>H){escaped++;break;}
     if(t>=L[h]){
       ++checked;if(y>=x){++fail;cout<<"FAIL "<<x<<" "<<h<<" "<<t<<" "<<y<<"\n";}
       if((uint64_t)t>maxt){maxt=t;maxtx=x;}
       if((uint64_t)h>maxh)maxh=h;break;
     }
   }
 }
 cout<<"checked "<<checked<<" fail "<<fail<<" escaped "<<escaped<<" overflow "<<overflow
 <<" maxh "<<maxh<<" maxt "<<maxt<<" max_t_seed "<<maxtx<<" maxy "<<maxy<<endl;
 return fail||overflow?1:0;
}
```
This checks t>=bit_length(3^h) using the exact table, never floating logarithms. Odd starts are scanned exhaustively; escape beyond H would be outside the theorem and overflow would be unresolved, but neither happened.

Roots: [Collatz weighted Ferrers descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [centered table overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [entropy threshold phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md). Peer modular signed-page work distinguishes finite first-hit certificates from global descent; this is a numerical theorem with an explicit replay, not the complete coefficient-stopping conjecture.
