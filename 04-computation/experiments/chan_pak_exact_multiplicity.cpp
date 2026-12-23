// Input: gentourng -q 9, one orientation per unlabeled tournament.
#include <cassert>
#include <iostream>
#include <string>
#include <numeric>
using namespace std;
int main() {
    string word;
    int seen=0, used=0;
    long long lower=0; int witnessed=0;
    while (cin >> word) {
        assert(word.size()==36);
        ++seen;
        int adj[9]={}, pos=0;
        for (int i=0;i<9;i++) for (int j=i+1;j<9;j++)
            if(word[pos++]=='1') adj[i]|=1<<j; else adj[j]|=1<<i;
        // Strong iff no nonempty proper union of rows with no exit.
        int reach[512]={}, full[512]={}, paths[512][9]={};
        bool strong=true;
        for(int s=1;s<511;s++){
            reach[s]=reach[s&(s-1)] | adj[__builtin_ctz(s)];
            if(!(reach[s]&~s)){strong=false;break;}
        }
        if(!strong)continue;
        full[0]=1;
        for(int s=1;s<=511;s++)for(int m=s;m;m&=m-1){
            int i=__builtin_ctz(m),rest=s^(1<<i);
            int a=!rest;
            for(int j=adj[i]&rest;j;j&=j-1)a+=paths[rest][__builtin_ctz(j)];
            paths[s][i]=a;
            full[s]+=a;
        }
        long long g=full[511], f=0;
        for (int s=0;s<=511;s++) f+=1LL*full[s]*full[511^s];
        if(g>4000 || gcd(f,11LL*17)!=1) continue;
        long long odd=f;
        bool admissible=true;
        for (int j=2;j<=400;j++){
            if(g%j==0)admissible=false;
            while(odd%j==0)odd/=j;
        }
        // With f below 160000 there is at most one prime above 400.
        assert(f<160000);
        if(!admissible || (odd>1 && odd<=4000))continue;
        if(f%5179==0)++witnessed;
        cout<<g<<" "<<f<<" "<<word<<"\n";
        ++used;
        lower+=1000000000/f;
    }
    assert(seen==191536 && witnessed>0);
    cerr << witnessed<<" "<< seen<<" "<<used<<" "<<lower<<"\n";
}
