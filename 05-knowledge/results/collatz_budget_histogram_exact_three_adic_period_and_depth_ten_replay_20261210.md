# Exact 3-adic periods of the full Collatz budget histogram

December 10, 2026. The [fixed-budget residue clock](harmonic_collatz_fixed_odd_budget_exact_residue_clock_20261210.md) acts on start differences. The **full** histogram, including its stationary part, has a different clock when counts are taken modulo powers of three. It can be determined for every truncation, not just budgets below the first phase scale. A separate nested-register replay extends the sharp finite erasure theorem through budget ten. These are random symbolic residue identities, not deterministic Collatz descent.

## The exact full-histogram period

Write \(d=2\cdot3^{j-1}\) for the unit period modulo \(3^j\), let \(T(z)=U+zV\) for the branches \(x/2\) and \((3x+1)/2\), and keep degrees through \(b\) in \(z\). Take all count coefficients modulo \(3^s\), with \(j,s\ge1\). If \(b=0\), the least time period of the whole matrix bank is \(d\). If \(b\ge1\), it is
\[
 \boxed{\displaystyle
 d\,3^{\,s-1+\lceil\log_3(1+b/3^{j-1})\rceil}.}
\]
This is the least period of the full operator bank, not necessarily the period of an individual row. It holds from step zero; the bank is invertible as a truncated power series because its constant term is a permutation.

To prove it, put \(R=T^d-I\) and \(A=(1+z)^d-1\). The fixed-budget clock says \(R\) has image in constant functions. On constants it acts by \(A\), so \(R^2=AR\) and
\[
 T^{dq}-I=B_q(z)\,R,\qquad
 B_q(z)=\frac{(1+z)^{dq}-1}{(1+z)^d-1}
        =\sum_{\nu=0}^{q-1}(1+z)^{d\nu}.
\]
The coefficient of \(z\) in \(R\) has entries equal to one in its unit columns: one odd step anywhere over a whole unit period visits each unit exactly once, and adding \(3x\) just permutes those addresses. Thus some entry of \(R\) is \(z\) times a unit power series over \(\mathbb Z_3\). Divisibility of \(B_qR\) through degree \(b\) is **equivalent** to divisibility of \(B_q\) through degree \(b-1\); there is no loss from the matrix product.

Write \(q=3^h u\) with \(3\nmid u\). The extra factor from \(u\) is a scalar unit, so it suffices to study
\[
 B_{3^h}(z)=
 \prod_{\ell=0}^{h-1}
 [1+(1+z)^{d3^\ell}+(1+z)^{2d3^\ell}].
\]
Every factor has constant coefficient \(3\). Its first coefficient prime to three is at degree \(2\cdot3^{j-1+\ell}\), because modulo three the bracket is \(((1+z)^{d3^\ell}-1)^2\). If \(h<s\), the constant \(3^h\) survives modulo \(3^s\). If \(h\ge s\), a surviving coefficient needs at least \(h-s+1\) factors contributing unit coefficients. The earliest possible degree chooses exactly the first \(h-s+1\) factors at their first unit terms and the rest at their constants. This configuration is unique at that degree; all other contributions there are divisible by \(3^s\). The term has valuation exactly \(s-1\), so it cannot cancel. Thus the first surviving **matrix budget** is
\[
 1\quad(h<s),\qquad
 1+3^{j-1}(3^{h-s+1}-1)\quad(h\ge s).
\]
The stated period follows, since a period must already be a multiple of \(d\) on the zero-budget permutation. For example at modulus \(9\), precision \(s=1\), the full histogram through budgets 1 to 6 has period 18, and through budgets 7 to 24 has period 54. At higher precision these periods gain the factor \(3^{s-1}\).

## Sharp erasure for fixed budgets through ten, at every deeper modulus

For \(2\le b\le10\) and \(a>b\), with \(k\ge b\), the budget-\(b\) output distribution modulo \(3^a\) is independent of the start exactly when
\[
 k\bmod(2\cdot3^{a-1})<b .
\]
Sufficiency is the fixed-budget theorem. For necessity, start-independence forces the count of every address projected modulo \(3^b\) to be divisible by \(3^{a-b}\): before projection the start acts by translations of \(3^b\mathbb Z/3^a\), whose orbits each have size \(3^{a-b}\). Let \(s=a-b\) and now \(d=2\cdot3^{b-1}\). In precision one the base test below proves that no budget row vanishes for \(b\le k<3d\). The exact histogram period in precision \(s\) is \(3^s d\), since \(b<3^{b-1}\). Suppose vanishing at precision \(s\ge2\). By induction its time, read modulo \(3^s d\), has the form \(r+m3^{s-1}d\) with \(r<b\), \(m=0,1,2\). Through budget \(b\) every \(A_\ell=(1+z)^{d3^\ell}-1\) is divisible by three, so every bracket \(3+3A_\ell+A_\ell^2\) is \(3\bmod9\). It follows that
\[
 T^{m3^{s-1}d}\equiv I+m3^{s-1}R \pmod {3^s,z^{b+1}}.
\]
The coefficient at budget \(b\) of \(T^r\) is zero. The coefficient of \(T^rR\) from start zero is, modulo 3, the nonzero tested row at \(r+d\). Thus \(m=0\) is forced. This is the lifting argument, with the precise full-histogram period now explicit.

### Nested base replay

For a word of current budget \(u\), keep its scaled address \(2^k x_{\rm out}\) only modulo \(3^u\). An even step preserves it and an odd step from budget \(u-1\) sends \(x\) to \(3x+2^k\), which depends on \(x\) only modulo \(3^{u-1}\). Thus row \(u\) (including every intermediate budget) needs only \(3^u\) residues, not \(3^b\). Descend through the budgets to update in place. Counting active cells incrementally gives \(O(9^b)\) arithmetic operations and \(O(3^b)\) memory over the required time interval, removing the extra factor of \(b\) from the high register.

The replay found no vanishing row for \(b=2,\ldots,10\). The new full intervals at \(b=8,9,10\) were \([8,13121], [9,39365], [10,118097]\), respectively. Exact loop:

~~~cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
int main() {
  for (int b=2;b<=10;++b) {
    std::vector<int> p(b+1,1);
    for(int j=1;j<=b;++j) p[j]=3*p[j-1];
    std::vector<std::vector<uint8_t>> f(b+1);
    for(int j=0;j<=b;++j) f[j].resize(p[j]);
    f[0][0]=1;
    int pow2=1, support=0;
    for(int t=0;t<2*p[b]-1;++t) {
      for(int j=std::min(b,t+1);j>=1;--j) {
        int addr=pow2%p[j];
        for(int i=0;i<p[j-1];++i) {
          int old=f[j][addr];
          int now=(old+f[j-1][i])%3;
          f[j][addr]=now;
          if(j==b) support+=(now!=0)-(old!=0);
          addr+=3;
          if(addr>=p[j]) addr-=p[j];
        }
      }
      pow2=(2*pow2)%p[b];
      if(t+1>=b) assert(support>0);
    }
  }
}
~~~

Scaling back by the unit \(2^k\) does not change whether the histogram vanishes. The finite base claim does not assert the corresponding nonvanishing for all \(b\), and even an all-budget result here would still need a separate bridge to a deterministic orbit's actual itinerary.
