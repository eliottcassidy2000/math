// Read gentourng -q 9. Output distinct triples admitting +240 at slot 3.
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <string>
using namespace std;
int main(){
    set<array<int,3>> triples;
    string code;
    int seen=0;
    while(cin >> code){
        ++seen;
        assert(code.size()==36);
        int adj[9]={}, pos=0;
        for(int i=0;i<9;i++) for(int j=i+1;j<9;j++){
            if(code[pos++]=='1') adj[i]|=1<<j;
            else adj[j]|=1<<i;
        }
        int paths[512]={1}, first[512][9]={};
        for(int s=1;s<=511;s++) for(int b=s;b;b&=b-1){
            int i=__builtin_ctz(b), rest=s^(1<<i), count=!rest;
            for(int u=adj[i]&rest;u;u&=u-1) count+=first[rest][__builtin_ctz(u)];
            first[s][i]=count;
            paths[s]+=count;
        }
        long long k=0,t=0;
        for(int s=0;s<=511;s++){
            long long two=paths[s];
            for(int u=s;u;u=(u-1)&s) two+=paths[u]*paths[s^u];
            k+=paths[s]*paths[511^s];
            t+=two*paths[511^s];
        }
        assert(k<=3628800 && t<=19958400);
        triples.insert({paths[511],int(k),int(t)});
    }
    assert(seen==191536);
    int n=0;
    for(auto [h,k,t]:triples) if(triples.count({h,k,t+240})){
        cout<<h<<" "<<k<<" "<<t<<"\n";
        ++n;
    }
    assert(n==253);
}
