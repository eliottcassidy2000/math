# Four interior marks shield the first 16,777,216 actual prime parities

Keep the parity of every genuine half-gap from 3 through prime 310,248,343, but allow the heights under those parities to range in {0,1,2,3}. A height 1 or 2 is an interior mark. On this **synthetic decoration of the actual parity tape**, exactly **four protected interior marks** guarantee a safe wall against all choices elsewhere. One optimal set is **{0,1,9,24}**. In fact there are precisely **4,071** four-mark sets. This does not mean the true large prime gaps can be replaced by four edits, or that the walls beyond the tested prefix are known.

## Tradeoff between how many marks and how early

For any finite parity tape beginning odd, let w be its Pascal transform and let b(j) be the last index at most j with w=1. The [exact cap-three interval theorem](https://github.com/eliottcassidy2000/math/blob/1edf2eda1e8947a9145d1996a75b63de32395f19/research/gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md) says the protected marks must hit every [j−b(j),j]. If all remaining digits are made extreme, missing one interval gives a failing completion; adding other interior marks never breaks a completed cover. The first mark is 0.

Let R=max_j(j−b(j)), the longest zero run of w including a terminal run. The least possible last location of a certifying mark is exactly R: an interval starts there, and all positions through R hit every interval. More sharply, the minimum number of marks can also be attained within that earliest span. Run the right-endpoint greedy interval hitter. If it ever picks to the right of R, that pick is its last, and replacing it by R hits all intervals it previously covered, since their left ends are ≤R and their right ends ≥the old pick. The disjoint triggering intervals prove that the number of marks has not been increased or understated.

## Exact finite result

The unique longest run of 24 ends at tick 1,451,862; the earlier million-prefix maximum is 21. Both 24 and its unique occurrence remain unchanged on extending from 2²¹ to 2²⁴. This extends the earlier [four-million Pascal analysis](https://github.com/eliottcassidy2000/math/blob/98f26597ddfb0b0cbc4b20a512a48ad3864e7c19/research/gilbreath-actual-prime-pascal-plateaus-four-million.md). The four greedy witnesses are the disjoint intervals [0,0], [1,1], [2,9], [10,1422]. They certify the lower bound of four, while the shortest-span cover is {0,1,9,24}.

The witnesses and the existence of a left end 24 force any four-mark cover to be {0,1,a,b} with 2≤a≤9 and 24≤b≤1422. For each a, the first missed right endpoint using only {0,1,a} is respectively
```
a       2  3  4  5   6   7    8    9
miss   10 11 12 13 334 986 1421 1422
```
At b≥24 all intervals ending at or after b contain b. Thus a choice succeeds iff 24≤b≤miss(a), giving 311+963+1398+1399=4071. In the minimum span (b=24), exactly four choices work, a∈{6,7,8,9}. The same four chosen sites can be implemented by the parity-matching inner heights (1 for odd, 2 for even), with no changes to the retained parity. No uniform statement about R for the infinite prime parity tape follows.

```cpp
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main(){
 const unsigned K=24,N=1u<<K,L=350000000;
 vector<uint8_t>C(L/2+1);for(unsigned p=3;p<=L/p;p+=2)if(!C[p/2])for(unsigned j=p*p/2;j<C.size();j+=p)C[j]=1;
 vector<uint8_t> a(N);unsigned prev=3,j=0;
 for(unsigned p=5;p<=L&&j<N;p+=2)if(!C[p/2]){a[j++]=((p-prev)/2)&1;prev=p;}if(j!=N||a[0]!=1)return 1;
 vector<uint8_t>().swap(C);
 for(unsigned b=1;b<N;b*=2)for(unsigned i=0;i<N;i+=2*b)for(unsigned j=0;j<b;j++)a[i+b+j]^=a[i+j];
 int m=0,maxcount=0,last=-1,largest_end=-1;vector<int> marks,starts;
 int miss[10]={};for(unsigned j=0;j<N;j++){
  if(a[j])last=j;
  int start=j-last;for(int k=2;k<=9;k++)if(!miss[k]&&start>1&&!(start<=k&&k<=int(j)))miss[k]=j;
  if(start>m){m=start;maxcount=1;largest_end=j;}else if(start==m)maxcount++;
  if(marks.empty()||marks.back()<start){marks.push_back(j);starts.push_back(start);}
  if(j+1>=1u<<20 && ((j+1)&j)==0){cout<<j+1<<" longest "<<m<<" occurrences "<<maxcount<<" first end "<<largest_end<<" marks";for(size_t i=0;i<marks.size();i++)cout<<" "<<(i+1==marks.size()?min(marks[i],m):marks[i]);cout<<" witness";for(size_t i=0;i<marks.size();i++)cout<<" ["<<starts[i]<<","<<marks[i]<<"]";cout<<endl;}
 }
 for(int k=2;k<=9;k++)cout<<k<<" "<<miss[k]<<endl;
}
```
