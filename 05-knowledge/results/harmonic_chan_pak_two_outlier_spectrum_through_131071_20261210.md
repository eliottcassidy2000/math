# Two-outlier Chan–Pak coverage through 131,071

December 10, 2026. Extends the [two-outlier certificate at 1,023](chan_pak_two_outlier_exact_capped_spectrum_1023_20261210.md) and [the 32,767 witness table](harmonic_chan_pak_two_outlier_spectrum_through_32767_20261210.md). Every positive odd integer through **131,071** occurs except 7 and 21, using a transitive backbone and two marked vertices. The largest saved backbone has **12 vertices**, so the largest board has 14. The excluded counts are already globally ruled out by [the existing Busch-bound argument](../../06-writeups/research-document-for-mathematicians.md#8-permanent-gaps-h--7-and-h--21-are-impossible).

| Target range | Verified witnesses | Largest saved backbone |
| --- | ---: | ---: |
| [1–32,767](harmonic_chan_pak_two_outlier_witnesses_through_32767_20261210.tsv) | 16,382 | 11 |
| [32,769–65,535](harmonic_chan_pak_two_outlier_witnesses_32769_65535_20261210.tsv) | 16,384 | 11 |
| [65,537–98,303](harmonic_chan_pak_two_outlier_witnesses_65537_98303_20261210.tsv) | 16,384 | 12 |
| [98,305–131,071](harmonic_chan_pak_two_outlier_witnesses_98305_131071_20261210.tsv) | 16,384 | 12 |

The construction search used the clipped two-outlier register with traversal cap fourteen, stopping when the entire allowed interval was covered. It visited 26,966,168 candidate transitions. The table is a witness certificate, not a claim that the words are shortest. Each word independently passed ordinary subset-and-last-vertex DP; the three new tables were checked after downloading the committed copies on main. The witness strategy need not be exhaustive because it has a verified witness for each allowed target and the only omissions already have proofs of impossibility.

For each row, the two marked vertices are ordered 0→1. The backbone is transitive; bit i in each base-four digit records the backbone vertex beating mark i. The verifier below checks every row's count and contiguous target coverage.

```cpp
#include<bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int lo=stoi(argv[2]),hi=stoi(argv[3]),pass=0,maxlen=0;ifstream in(argv[1]);string line;getline(in,line);
 if(line!="H\tword")return 2;
 for(int h=lo;h<=hi;h+=2){
  if(h==7||h==21)continue;
  if(!getline(in,line))return 3;auto t=line.find('\t');if(t==string::npos||stoi(line.substr(0,t))!=h)return 4;
  string w=line.substr(t+1);maxlen=max(maxlen,(int)w.size());int n=w.size()+2,N=1<<n,v=0;vector<int>A(n),dp(n*N);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    bool arc=i>=2||j<2||!((w[j-2]-'0')>>i&1);
    if(arc)A[i]|=1<<j;else A[j]|=1<<i;
  }
  for(int i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  for(int s=1;s<N;s++)for(int q=s;q;q&=q-1){int i=__builtin_ctz((unsigned)q),c=dp[s*n+i];
    if(c)for(int b=A[i]&~s;b;b&=b-1){int t=b&-b,j=__builtin_ctz((unsigned)t);dp[(s|t)*n+j]+=c;}}
  for(int i=0;i<n;i++)v+=dp[(N-1)*n+i];
  if(v!=h){cerr<<h<<" "<<w<<" "<<v<<"\n";return 5;}pass++;
 }
 if(getline(in,line))return 6;
 cout<<lo<<".."<<hi<<": "<<pass<<" verified, max backbone "<<maxlen<<"\n";
}
```

Compile with `c++ -O3 -std=c++17 verify.cpp -o verify`, then invoke `./verify file.tsv lo hi` with the inclusive odd endpoints of each table. The path DP counts fit in signed 32-bit integers: every induced subset has at most the full board's number of paths, by the deterministic path-merge injection. The result is a finite two-outlier coverage theorem, not a proof of the infinite Chan–Pak range conjecture.
