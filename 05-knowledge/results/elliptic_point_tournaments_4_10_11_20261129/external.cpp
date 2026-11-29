#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>
using u128=__uint128_t;
void print(u128 x){
    std::string s;
    do{s.push_back('0'+x%10);x/=10;}while(x);
    for(auto i=s.rbegin();i!=s.rend();++i)std::cout<<*i;
}
u128 count(int d,bool edit){
    struct Site{int block,local,limit;};
    std::vector<Site> w;
    for(int i=0;i<5;i++)
        if(i==0||i==d){for(int j=0;j<5;j++)w.push_back({i,j,1});}
        else w.push_back({i,0,5});
    int k=w.size(),N=1;
    std::vector<int> mask(k),step(k);
    for(int i=0;i<k;i++){step[i]=N;N*=w[i].limit+1;}
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(i!=j){
        auto a=w[i],b=w[j];
        int dist=(a.block==b.block?b.local-a.local:b.block-a.block)+5;dist%=5;
        bool arc=dist==1||dist==2;
        if(edit&&a.local==0&&b.local==0&&((a.block==0&&b.block==d)||(a.block==d&&b.block==0)))arc=!arc;
        if(arc)mask[i]|=1<<j;
    }
    std::vector<u128> dp(k*N);
    for(int i=0;i<k;i++)dp[k*step[i]+i]=1;
    int cov[]={0,15,90,210,240,120};u128 total=0;
    for(int s=1;s<N;s++){
        int room=0;u128 weight=1;
        for(int i=0;i<k;i++){
            int n=s/step[i]%(w[i].limit+1);
            if(n<w[i].limit)room|=1<<i;
            weight*=w[i].limit==1?n:cov[n];
        }
        for(int i=0;i<k;i++)if(auto v=dp[k*s+i]){
            total+=weight*v;
            for(int r=room&mask[i];r;r&=r-1){
                int j=__builtin_ctz(r);dp[k*(s+step[j])+j]+=v;
            }
        }
    }
    return total;
}
int main(){
    for(int d:{1,2}){
        assert(count(d,false)==2398512090439546875ULL);
        auto value=count(d,true);
        assert(value==(d==1?2368125126223252875ULL:2368524994898889375ULL));
        print(value);std::cout<<"\n";
    }
}
