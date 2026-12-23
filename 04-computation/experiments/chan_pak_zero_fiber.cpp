// Count only e=0. Read nauty gentourng -cq orders 3..9 from stdin.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using I = int64_t;
struct Port {int h,u;};
using Library = set<pair<int,int>>;
int starts[512][9], paths[512];

void add(const string& str, Library& seen){
    int n=3,m=0,arcs[9]={};
    while(n*(n-1)/2 < int(str.size())) ++n;
    assert(n<=9 && n*(n-1)/2==int(str.size()));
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
    if(gcd(h,f)!=1)return;
    for(int i=0;i<n;++i)if(h<=u[i] && gcd(h,u[i])==1)
        seen.insert({u[i],h});
}

// v odd >=3. The low-first bits of v-1 are the losses of the apex.
pair<int,I> binary(int v){
    int n=32-__builtin_clz(v-1);
    I f=2LL<<n,s=0,t=0;
    int b=1,jump=0,prev=0;
    for(int j=0;j<n;++j){
        int w=1-(((v-1)>>j)&1);
        if(!w){
            b+=jump+prev;
            f+=(s+t)<<(n-j);
        }
        jump=2*jump+w;
        prev=w;
        s=3*s+(I(w)<<j);
        t+=I(w)<<j;
    }
    return {b,f};
}


// Points of the projective line mod 7. A bucket fixes b/v, with 7 = infinity.
int slope(int b,int v){
    static const int inv[7]={0,1,4,5,2,3,6};
    assert(b%7 || v%7);
    return v%7?(b%7)*inv[v%7]%7:7;
}

void report(int P,int c,const vector<bool>& prime,const vector<uint8_t>& count,const char* label){
    cout<<label<<" "<<c<<"\n";
    const int thresholds[]={1,2,3,5,10,15,20,25,30,40,50,60,70,80,90,100};
    int last[256]={}, freq[256]={};
    for(int p=23;p<=P;p+=2)if(prime[p]){
        int n=count[p/2];
        last[n]=p; ++freq[n];
    }
    // Cumulative counts for each threshold. Values cap at 255.
    for(int n=1;n<256;++n){
        last[n]=max(last[n],last[n-1]);
        freq[n]+=freq[n-1];
    }
    for(int a:thresholds)cout<<a<<" "<<freq[a-1]<<" "<<last[a-1]<<"\n";
    for(int l:{23,500000,1000000,10000000,20000000,55000000}){
        if(l>=P)break;
        int x=0;
        while(x<256 && last[x]<l)++x;
        if(x<256)cout<<"min from "<<l<<" is "<<x<<" at "<<last[x]<<"\n";
    }
}

// Primes >= 23 cannot themselves fall in the zero mod 7 bucket.
// c=1 uses its complement and c=7 uses just that bucket.
// All target indices fit in 32 bits since h*b <= u*v <= top/2.
// A fallback for the small targets. Keep h >= u/2, drop u < v,
// allow the singleton and count each right coordinate just once.
void small_box(const vector<Port>& left){
    constexpr int cap=1000000;
    vector<int> count(cap+1),last(cap+1);
    for(int v=1;v<=cap/2;v+=2){
        auto [b,f]=v==1 ? pair<int,I>{1,2} : binary(v);
        if(gcd(b,v)>1 || gcd(I(b),f)>1)continue;
        auto record=[&](int n){
            if(n<=cap && last[n]!=v){++count[n];last[n]=v;}
        };
        record(2*v+b);
        for(auto [h,u]:left){
            if(2*u*v>cap)break;
            record(2*u*v+h*b);
        }
    }
    vector<int> misses;
    cout<<"small misses";
    for(int n=23;n<cap;n+=2)if(!count[n]){
        misses.push_back(n);cout<<" "<<n;
    }
    cout<<endl;
    assert((misses==vector<int>{25,27,29,31,33,39,41,43,47,49,55,63,67,69,75,87,101,119,167,231}));
}

int main(int argc,char** argv){
    const int P=argc>1?stoi(argv[1]):100000000;
    assert(23<=P && P<=100000000);
    Library seen;
    string code;
    while(cin>>code)add(code,seen);
    vector<Port> left;
    for(auto [u,h]:seen)if(u>=3 && h*2>=u)left.push_back({h,u});
    cout<<"library "<<seen.size()<<" left "<<left.size()<<endl;
    assert(seen.size()==698496 && left.size()==427544);
    small_box(left);
    vector<Port> right[8];
    int nright=0;
    for(int v=3;v<(1<<23);v+=2){
        auto [b,f]=binary(v);
        assert(b%2==1 && b<=v);
        if(gcd(b,v)!=1 || gcd(I(b),f)!=1)continue;
        right[slope(b,v)].push_back({b,v});
        ++nright;
    }
    cout<<"right "<<nright<<endl;
    assert(nright==2347345);
    vector<bool> prime(P+1,true);
    for(int p=2;p*p<=P;++p)if(prime[p])for(int i=p*p;i<=P;i+=p)prime[i]=false;
    for(int c:{1,7}){
        vector<uint8_t> count(P/2+1),small(count.size());
        int top=c*P;
        for(auto [h,u]:left){
            if(2*u*u>top)break;
            I low=I(u)*u*u;  // The narrower experiment imposes u^3 <= N.
            int only=slope(14-2*(u%7),h);
            for(int k=0;k<=7;k++){
                if((c==7)!=(k==only))continue;
                auto& ports=right[k];
                int hi=top/(2*u);
                auto it=upper_bound(ports.begin(),ports.end(),u,[](int k,Port r){return k<r.u;});
                for(;it!=ports.end() && it->u<=hi;++it){
                    int n=h*it->h+2*u*it->u;
                    if(n>top)continue;
                    int index=n/(2*c);
                    if(count[index]<255)++count[index];
                    if(n>=low && small[index]<255)++small[index];
                }
            }
        }
        report(P,c,prime,count,"all");
        report(P,c,prime,small,"cube");
        cout<<flush;
    }
}
