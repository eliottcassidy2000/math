# Rule 30 traveling waves from reversible drift registers

11 December 2026. Following [Shannon's torus transposition and short census](https://github.com/eliottcassidy2000/math/commit/f974bdd5278b426c2feba98040b1289457ec287f), use the sheared reflected rule F(a)=S²a XOR (Sa OR a), with (Sa)_i=a_(i+1). Rather than fix ring size, fix drift. This detects a width-19 spatial cycle well outside the short census.

## Fixing drift instead of ring diameter

If F(a)=S^(-k)a with k>=1, shift the equation by k to get

    a_(j+k+2) = a_j XOR (a_(j+k+1) OR a_(j+k)).

This is a shift register of h=k+2 bits. Appending the next bit uniquely determines the bit that was dropped, so the register is a permutation. Its cycles classify every primitive traveling necklace of that drift, at all diameters: each wave is read as the successive least bits of its register orbit, and conversely adjacent h-bit blocks recover that orbit. In particular no primitive wavelength exceeds 2^h-1 (there is a distinct zero fixed point, and that bound covers the zero wave too). For context, the relation between spiral boundary conditions and nonlinear feedback shift registers is described in [Wolfram's notes](https://wolframscience.com/nks/notes-10-10--nonlinear-feedback-shift-registers/).

The permutation has even sign for h>=4. Its cyclic coordinate rotation is even, because an adjacent coordinate transposition acts by 2^(h-2) transpositions of register words. The feedback toggle after rotating swaps exactly 3*2^(h-3) pairs, one per assignment to the other coordinates whose two control bits are not both zero. Consequently the total register cycle count is always even for h>=4. At h=3 it is odd.

For least spatial period l, the least temporal period is l/gcd(l,k). A column is identically zero iff its coset modulo gcd(l,k) contains no one. This tests Shannon's zero-free mark without building the torus.

## Width 19 has a zero-free wave of length 95

The h=12 register, started at 89 (bit i is the i-th cell of the block), has primitive period 95. Its row is the 95-bit little-endian word with hexadecimal integer `0xd7b285d9a2e6d393cfc7059` (include leading zero bits up to length 95). As a second verification, the literal spatial recurrence agrees at all 95 sites. It has 50 ones and hits each residue class modulo 5. Thus its formal temporal period is 19 and it gives a zero-free 95-cycle for the width-19 phase map G.

The exact census below exhausts **negative drifts -1 through -24**, at all wavelengths. The only period-19 entry in that range is the 95-cycle above; the only period-17 entries are the same 17-site necklace at drifts -3 and -20 (congruent mod 17). Shannon identified the latter necklace at its equivalent positive drift 14. For all other drifts and for phase cycles not moving rigidly at each temporal tick, no claim of completeness is made. This is a formal torus, not an eventually periodic column of the physical single-seed cone.

```text
k=1 cycles=3 longest=5
k=2 cycles=2 longest=15
k=3 cycles=4 longest=17 (w=17,l=17,seed=3,zeroFree=1)
k=4 cycles=2 longest=63
k=5 cycles=4 longest=96
k=6 cycles=4 longest=129
k=7 cycles=4 longest=400
k=8 cycles=6 longest=324
k=9 cycles=6 longest=1839
k=10 cycles=8 longest=1249 (w=19,l=95,seed=89,zeroFree=1)
k=11 cycles=6 longest=6409
k=12 cycles=6 longest=14974
k=13 cycles=12 longest=14989
k=14 cycles=10 longest=30090
k=15 cycles=10 longest=93436
k=16 cycles=8 longest=239683
k=17 cycles=12 longest=354490
k=18 cycles=10 longest=855508
k=19 cycles=14 longest=1999864
k=20 cycles=10 longest=2912285 (w=17,l=17,seed=445347,zeroFree=1)
k=21 cycles=14 longest=3688140
k=22 cycles=16 longest=5501001
k=23 cycles=12 longest=20192047
k=24 cycles=14 longest=28006368
```

## Replay

Enumerate each register cycle once, using 1 bit of workspace per word, and independently check every selected witness in the original ring equation.

```cpp
#include <bits/stdc++.h>
using namespace std;
int main(){
 for(unsigned h=3;h<=26;++h){
   const uint32_t n=1u<<h;
   vector<bool> seen(n);
   vector<pair<uint32_t,uint32_t>> c;
   for(uint32_t x=0;x<n;++x)if(!seen[x]){
     uint32_t z=x,l=0;
     do{
       if(seen[z])abort();
       seen[z]=true;
       uint32_t f=(z&1u)^(((z>>(h-2))|(z>>(h-1)))&1u);
       z=(z>>1)|(f<<(h-1)); l++;
     }while(z!=x);
     c.push_back({l,x});
   }
   sort(c.begin(),c.end(),greater<pair<uint32_t,uint32_t>>());
   cout<<"k="<<h-2<<" cycles="<<c.size()<<" longest="<<c[0].first;
   for(auto [l,x]:c){auto d=gcd(l,h-2),w=l/d;if(w!=17&&w!=19)continue;
      vector<unsigned> b(l);uint32_t z=x;vector<bool> cover(d);
      for(unsigned i=0;i<l;i++){
        b[i]=z&1; if(b[i])cover[i%d]=true;
        uint32_t f=(z&1u)^(((z>>(h-2))|(z>>(h-1)))&1u);
        z=(z>>1)|(f<<(h-1));
      }
      for(unsigned i=0;i<l;i++)if((b[(i+2)%l]^(b[(i+1)%l]|b[i]))!=b[(i+l-(h-2)%l)%l])abort();
      cout<<" (w="<<w<<",l="<<l<<",seed="<<x<<",zeroFree="<<(count(cover.begin(),cover.end(),true)==d)<<")";
   }
   cout<<endl;
 }
}
```
