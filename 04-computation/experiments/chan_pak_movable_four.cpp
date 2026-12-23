// Count only e=0. Read nauty gentourng -cq orders 5..9 from stdin.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
struct Port {int h,u;};
using Library = set<pair<int,int>>;
int starts[512][9], paths[512]; // ordered subset paths by first vertex, and totals

void add(const string& str, Library& seen){
    int n=3,m=0,arcs[9]={};
    while(n*(n-1)/2 < int(str.size())) ++n;
    assert(n>=5 && n<=9 && n*(n-1)/2==int(str.size()));
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
        if(str[m++]=='1') arcs[i]|=1<<j; else arcs[j]|=1<<i;
    int all=(1<<n)-1;
    paths[0]=1;
    for(int s=1;s<=all;++s){
        paths[s]=0;
        for(int t=s;t;t&=t-1){
            int i=__builtin_ctz(t),r=s^(1<<i),a=!r;
            for(int b=arcs[i]&r;b;b&=b-1)a+=starts[r][__builtin_ctz(b)];
            starts[s][i]=a;
            paths[s]+=a;
        }
    }
    int h=paths[all],f=0,u[9]={};
    for(int s=0;s<=all;++s){
        int c=paths[all^s];
        f+=paths[s]*c;
        for(int t=s;t;t&=t-1){
            int i=__builtin_ctz(t);
            u[i]+=starts[s][i]*c;
        }
    }
    if(f%5==0 || gcd(h,f)!=1)return;
    for(int i=0;i<n;++i)if(h<=u[i] && gcd(h,u[i])==1)
        seen.insert({u[i],h});
}

// A bucket fixes b/v mod 7, with 7 = infinity.
int slope(int b,int v){
    static const int inv[7]={0,1,4,5,2,3,6};
    assert(b%7 || v%7);
    return v%7?(b%7)*inv[v%7]%7:7;
}

int main(){
    constexpr int M=20000000;
    Library seen;
    string code;
    while(cin>>code)add(code,seen);
    vector<Port> left,bucket[8];
    for(auto [u,h]:seen)if(u%5 && h>5){
        left.push_back({h,u});
        bucket[slope(h,u)].push_back({h,u});
    }
    cout<<"Strong cores "<<left.size()<<endl;
    vector<bool> prime(M+1,true);
    for(int i=2;i*i<=M;i++)if(prime[i])
        for(int j=i*i;j<=M;j+=i)prime[j]=false;
    assert(left.size()==500491);
    vector<int> hosts[2]={vector<int>(M/2+1),vector<int>(M/2+1)};
    for(int s:{0,1,2,3}){
        int f=64<<s;
        for(int c:{1,7}){
            int top=c*M;
            vector<uint16_t> ways(M/2+1);
            for(auto [h,u]:left){
                if(u*u>top/f)break;
                int only=slope(7-(3*(f%7)*(u%7))%7,h);
                for(int k=0;k<8;k++){
                    if(c==7 && k!=only)continue;
                    auto& r=bucket[k];
                    auto a=upper_bound(r.begin(),r.end(),u,[](int t,Port q){return t<q.u;});
                    for(int hi=top/(f*u);a!=r.end() && a->u<=hi;++a){
                        int n=5*h*a->h+f*u*a->u;
                        if(n>top)continue;
                        assert(n%2 && n%5 && !(n%c));
                        auto& m=ways[n/(2*c)];
                        if(m<65535)++m;
                    }
                }
            }
            for(int n=23;n<=M;n+=2)hosts[c==7][n/2]+=2*(s+2)*ways[n/2];
            int lm=0,lo=0,num=0;
            for(int n=23;n<=M;n+=2)if(n%5 && !ways[n/2]){
                lo=n;
                if(prime[n])lm=n,++num;
            }
            cout<<"s="<<s<<" c="<<c<<" last odd miss "<<lo<<" last prime miss "<<lm
                <<" total prime misses "<<num<<endl;
            for(int a:{2000000,5000000,10000000,15000000}){
                int m=65536,at=0;
                for(int p=a+1;p<=M;p+=2)if(prime[p] && ways[p/2]<m)
                    m=ways[p/2],at=p;
                cout<<"  above "<<a<<" min "<<m<<" at "<<at<<endl;
            }
        }
    }
    for(int c:{1,7}){
        const auto& v=hosts[c==7];
        int lm=0,lo=0,num=0;
        for(int n=23;n<=M;n+=2)if(n%5 && !v[n/2]){
            lo=n;
            if(prime[n])lm=n,++num;
        }
        cout<<"hosts c="<<c<<" last odd miss "<<lo<<" last prime miss "<<lm
            <<" total prime misses "<<num<<endl;
        for(int a:{2000000,5000000,10000000,15000000}){
            int m=1<<30,at=0;
            for(int p=a+1;p<=M;p+=2)if(prime[p] && v[p/2]<m)m=v[p/2],at=p;
            cout<<"  above "<<a<<" min "<<m<<" at "<<at<<endl;
        }
    }
}
