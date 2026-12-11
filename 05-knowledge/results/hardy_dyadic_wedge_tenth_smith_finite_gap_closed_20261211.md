# The tenth finite dyadic-wedge Smith digit is exact for all orders

For the trimmed raw signed multiplication wedge at modulus 2^k, the multiplicity at Smith valuation k−10 is
**m₁₀(k)=171k−1712 for k≥12.**
The first defined order, k=11, has multiplicity **170**, not 169.

The [eventual stationary cap proof](https://github.com/eliottcassidy2000/math/commit/79cca05d3b1bd5c526375e118fe69516fbb9814c) covers every k≥67. [Riemann's earlier ledger](riemann_dyadic_wedge_eighth_full_ninth_stable_smith_digits_20261211.md) gave the k=11 exception and the formula for k=12,…,17. The gap is now closed by direct exact Smith elimination at **every k=11,…,66** (56 consecutive orders), including an independent rerun of the early orders. In particular the last formerly unverified order, k=66, gives **9574**. This is a finite cutoff plus a full-state stationary proof, not an interpolation from the census.

## Reproduction

Use the published `templates.cjs` block of the [eventual proof](hardy_dyadic_wedge_tenth_stable_smith_digit_20261211.md) in RAW mode to generate the exact compressed modular inverse matrix. The final entry of each row of the replay output is the multiplicity of valuation nine in that scaled inverse, corresponding to valuation k−10 in the wedge. All lower entries were also checked against their already-proved formulas.

The C++ scan below moves an entirely even row out of the current unit-pivot candidate region instead of inspecting it repeatedly. The row stays even under the remainder of that precision layer: its entry at any odd pivot has an even elimination multiplier. It still participates in elimination, and it is returned to the candidate set after the even matrix is divided by two. This changes no module operation. The highest finite board has 29,748 rows/columns, so allow roughly 2 GB free disk and RAM for a run.

~~~sh
g++ -O3 -march=native census-fast.cpp -o census-fast
for k in $(seq 11 66); do
  n=$(RAW=1 node templates.cjs 10 "$k" raw.bin) || exit
  a=$(./census-fast "$n" 1024 < raw.bin) || exit
  e=$((171*k-1712))
  if [ "$k" = 11 ]; then e=170; fi
  test "${a##*,}" = "$e" || exit 1
  printf '%s %s %s\n' "$k" "$n" "$a"
done
~~~

~~~cpp
// Exact finite Smith census over Z/(2^R): unit pivots, then divide the even remainder.
// Input is a row-major square matrix in native-endian uint16_t.
// Output counts from valuation zero to R-1. Pivots are normalized modulo the current q.
#include <bits/stdc++.h>
using namespace std;
int main(int ac,char **av){
 if(ac!=3){cerr<<"usage: valuation_pivots DIM POWER_OF_TWO < row-major-uint16\n";return 2;}
 int n=stoi(av[1]),Q=stoi(av[2]);
 if(n<1||Q<2||Q>16384||(Q&(Q-1)))return 3;
 vector<uint16_t> buffer(size_t(n)*n);
 if(fread(buffer.data(),sizeof(uint16_t),buffer.size(),stdin)!=buffer.size())return 24;
 vector<uint16_t*> A(n);
 for(int i=0;i<n;i++)A[i]=buffer.data()+size_t(i)*n;
 int idx=0;
 for(int q=Q;q>=2;q/=2){
  int num=0;
  int scanEnd=n;
  while(idx<scanEnd){
   int v=-1;
   const auto* row=A[idx];
   for(int j=idx;j<n;j++)if(row[j]&1){v=j;break;}
   // A wholly even row stays even: its multiplier at each odd pivot is even.
   if(v<0){swap(A[idx],A[--scanEnd]);continue;}
   if(v!=idx)for(int i=idx;i<n;i++)swap(A[i][v],A[i][idx]);
   uint16_t* __restrict p=A[idx];unsigned inv=1;
   for(int i=0;i<4;i++)inv*=2u-unsigned(p[idx])*inv;
   vector<pair<int,int>> ranges;
   for(int j=idx+1;j<n;j+=64){
    const int end=min(n,j+64); bool active=false;
    for(int t=j;t<end;t++)if(p[t]){active=true;break;}
    if(active){
     if(!ranges.empty()&&ranges.back().second==j)ranges.back().second=end;
     else ranges.emplace_back(j,end);
    }
   }
   for(int i=idx+1;i<n;i++){
    uint16_t* __restrict row=A[i];int w=(inv*row[idx])&(q-1);
    if(!w)continue;
    for(auto [a,b]:ranges)
     for(int j=a;j<b;j++)row[j]=(row[j]-w*p[j])&(q-1);
    row[idx]=0;
   }
   idx++;num++;
  }
  if(q!=Q)cout<<',';
  cout<<num;
  for(int i=idx;i<n;i++)for(int j=idx;j<n;j++)A[i][j]>>=1;
 }
 cout<<'\n';
}
~~~

All 56 rows (order, dimension, valuation multiplicities 0 through 9 of the scaled inverse):

~~~text
11 1534 8,7,6,19,28,53,82,127,168,170
12 2046 9,8,7,22,33,64,103,170,253,340
13 2559 10,9,8,25,38,75,124,213,338,511
14 3072 11,10,9,28,43,86,145,256,423,682
15 3585 12,11,10,31,48,97,166,299,508,853
16 4098 13,12,11,34,53,108,187,342,593,1024
17 4611 14,13,12,37,58,119,208,385,678,1195
18 5124 15,14,13,40,63,130,229,428,763,1366
19 5637 16,15,14,43,68,141,250,471,848,1537
20 6150 17,16,15,46,73,152,271,514,933,1708
21 6663 18,17,16,49,78,163,292,557,1018,1879
22 7176 19,18,17,52,83,174,313,600,1103,2050
23 7689 20,19,18,55,88,185,334,643,1188,2221
24 8202 21,20,19,58,93,196,355,686,1273,2392
25 8715 22,21,20,61,98,207,376,729,1358,2563
26 9228 23,22,21,64,103,218,397,772,1443,2734
27 9741 24,23,22,67,108,229,418,815,1528,2905
28 10254 25,24,23,70,113,240,439,858,1613,3076
29 10767 26,25,24,73,118,251,460,901,1698,3247
30 11280 27,26,25,76,123,262,481,944,1783,3418
31 11793 28,27,26,79,128,273,502,987,1868,3589
32 12306 29,28,27,82,133,284,523,1030,1953,3760
33 12819 30,29,28,85,138,295,544,1073,2038,3931
34 13332 31,30,29,88,143,306,565,1116,2123,4102
35 13845 32,31,30,91,148,317,586,1159,2208,4273
36 14358 33,32,31,94,153,328,607,1202,2293,4444
37 14871 34,33,32,97,158,339,628,1245,2378,4615
38 15384 35,34,33,100,163,350,649,1288,2463,4786
39 15897 36,35,34,103,168,361,670,1331,2548,4957
40 16410 37,36,35,106,173,372,691,1374,2633,5128
41 16923 38,37,36,109,178,383,712,1417,2718,5299
42 17436 39,38,37,112,183,394,733,1460,2803,5470
43 17949 40,39,38,115,188,405,754,1503,2888,5641
44 18462 41,40,39,118,193,416,775,1546,2973,5812
45 18975 42,41,40,121,198,427,796,1589,3058,5983
46 19488 43,42,41,124,203,438,817,1632,3143,6154
47 20001 44,43,42,127,208,449,838,1675,3228,6325
48 20514 45,44,43,130,213,460,859,1718,3313,6496
49 21027 46,45,44,133,218,471,880,1761,3398,6667
50 21540 47,46,45,136,223,482,901,1804,3483,6838
51 22053 48,47,46,139,228,493,922,1847,3568,7009
52 22566 49,48,47,142,233,504,943,1890,3653,7180
53 23079 50,49,48,145,238,515,964,1933,3738,7351
54 23592 51,50,49,148,243,526,985,1976,3823,7522
55 24105 52,51,50,151,248,537,1006,2019,3908,7693
56 24618 53,52,51,154,253,548,1027,2062,3993,7864
57 25131 54,53,52,157,258,559,1048,2105,4078,8035
58 25644 55,54,53,160,263,570,1069,2148,4163,8206
59 26157 56,55,54,163,268,581,1090,2191,4248,8377
60 26670 57,56,55,166,273,592,1111,2234,4333,8548
61 27183 58,57,56,169,278,603,1132,2277,4418,8719
62 27696 59,58,57,172,283,614,1153,2320,4503,8890
63 28209 60,59,58,175,288,625,1174,2363,4588,9061
64 28722 61,60,59,178,293,636,1195,2406,4673,9232
65 29235 62,61,60,181,298,647,1216,2449,4758,9403
66 29748 63,62,61,184,303,658,1237,2492,4843,9574
~~~
