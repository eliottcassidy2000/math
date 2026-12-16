# The first actual eight-gap 6/12 collar

Gauss's [5·7·11 wheel bound](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) allows at most thirteen gaps after an initial gap four, and observed seven actual gaps through twenty million. An exact segmented sieve through **one billion** raises the attained length to **eight**, with one occurrence in that range:
```
41667343, 41667347, 41667359, 41667371, 41667377, 41667383, 41667389, 41667401, 41667407, 41667419
```
The 6/12 word, written in units of six after the leading four, is `22111212`. The counts for prefixes of lengths 1 through 8 are `765178,129554,20013,3439,534,64,10,1`. Every word with at least nine would contribute a length-nine prefix, and there are none with all endpoints in this range. This is a finite result, not a proof that eight is the all-prime maximum.

The positive witness can be checked independently of the billion search: trial-divide each listed endpoint through its integer square root, then test all odd intervening integers for the following divisors in increasing order (even integers are automatic).
```
41667345:3  41667349:193  41667351:3  41667353:7  41667355:5  41667357:3  41667361:19  41667363:3  41667365:5  41667367:7  41667369:3  41667373:11  41667375:3  41667379:13  41667381:3  41667385:5  41667387:3  41667391:17  41667393:3  41667395:5  41667397:89  41667399:3  41667403:29  41667405:3  41667409:7  41667411:3  41667413:347  41667415:5  41667417:3
```
The new word is not a prefix of any of the five wheel-maximum length-thirteen words. This means the longest actual prefix here and the longest admissible endpoint pattern are genuinely different templates, not the same word observed up to different cutoffs.

Independent segmented reproduction (C++17, argument `1000000000`):
```cpp

#include<bits/stdc++.h>
using namespace std;int main(int argc,char**argv){long long N=atoll(argv[1]),lo=1, size=2000000, pp=2,start=0;
vector<int> primes;vector<bool> z(sqrt(N)+3);
for(int p=2;1LL*p*p<=N;p++)if(!z[p]){primes.push_back(p);if((long long)p*p<(int)z.size())for(int k=p*p;k<(int)z.size();k+=p)z[k]=1;}
int best=0;bool active=false;string w;
long long hist[30]={};
for(lo=3;lo<=N;lo+=size){long long hi=min(N,lo+size-2);vector<uint8_t> a(size/2);
for(int p:primes)if(p!=2){long long j=max(1LL*p*p,((lo+p-1)/p)*p);if(!(j&1))j+=p;for(;j<=hi;j+=2*p)a[(j-lo)/2]=1;}
for(long long q=lo;q<=hi;q+=2)if(!a[(q-lo)/2]){
 long long d=q-pp;if(d==4){start=pp;w.clear();active=true;}
 else if(active&&(d==6||d==12)){w+=char('0'+d/6);hist[w.size()]++;if((int)w.size()>best){best=w.size();cout<<start<<" "<<q<<" "<<w<<endl;}}
 else active=false;
 pp=q;}}
cout<<N<<" "<<best<<" ";for(int j=1;j<=best;j++)cout<<hist[j]<<",";cout<<endl;
}

```
