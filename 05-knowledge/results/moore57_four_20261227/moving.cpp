// C++17. The only pruning predicates are necessary conditions from ADDRESSES.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_set>
#include <vector>
using namespace std;
using Row=array<int,4>;
using Mask=uint64_t;
constexpr int width=11;
int n,alphabet;
int deep;
bool used_long_search;
long long nodes, rank_tests;
unordered_set<Mask> seen;
int mag(int x) {int a=(x%71+71)%71;return min(a,71-a);}
int inverse(int x){int k=1;while((k*x)%71!=1)++k;return k;}
int bit(int i,int a){return width*i+a;}
Mask flag(int i,int a){return Mask(1)<<bit(i,a);}

template<int p> int rank_of(const vector<Row>& rows){
    using Vec=array<int,20>;
    Vec base[20]={};
    int count=0;
    for(auto r:rows){
        Vec v{};
        for(int j=0;j<4;j++){
            int a=r[j]-n;
            if(a)v[n*j+abs(a)-1]=a>0?1:p-1;
        }
        for(int i=0;i<4*n;i++) if(v[i]){
            if(!base[i][i]) {base[i]=v;count++;break;}
            auto &u=base[i];
            int x=u[i],y=v[i];
            for(int h=i;h<4*n;h++)
                v[h]=((long long)v[h]*x-(long long)u[h]*y)%p;
        }
    }
    return count;
}

bool cut(const vector<Row>& rows,int i,int x,int y,int rounds=30){
    // Repeatedly compare the two extreme triples and adjust the integer weights.
    int f[4][width]={};
    for(int rep=0;rep<rounds;++rep){
        int lo=100000,hi=-100000;
        Row a{},b{};
        for(auto r:rows)if(r[i]==x || r[i]==y){
            int w=f[0][r[0]]+f[1][r[1]]+f[2][r[2]]+f[3][r[3]];
            if(r[i]==x && w<lo)lo=w,a=r;
            if(r[i]==y && w>hi)hi=w,b=r;
        }
        if(lo>hi){
            int cost=0;
            for(int j=0;j<4;j++)if(i!=j){
                auto t=minmax_element(f[j],f[j]+alphabet);
                cost+=3*(*t.second-*t.first);
            }
            if(53*(lo-hi)>cost)return true;
        }
        bool changed=false;
        for(int j=0;j<4;j++)if(i!=j){
            ++f[j][a[j]];--f[j][b[j]];
            if(a[j]!=b[j]) changed=true;
        }
        if(!changed) return false;
    }
    return false;
}
bool prove(const vector<Row>& input,Mask omit){
    Mask P[4][width][4]={};
    unsigned U[4]={};
    vector<Row> rows;
    Mask state=0;
    for(auto r:input){
        Mask b=0;
        for(int i=0;i<4;i++)b|=flag(i,r[i]);
        if(omit&b) continue;
        rows.push_back(r);state|=b;
        for(int i=0;i<4;i++){
            U[i]|=1u<<r[i];
            for(int j=0;j<4;j++)P[i][r[i]][j]|=1u<<r[j];
        }
    }
    for(auto d:U)if(__builtin_popcount(d)<2)return true;
    if(!seen.insert(state).second)return true;
    nodes++;
    Mask dead=0;
    for(int i=0;i<4;i++)for(int a=0;a<alphabet;a++)if(U[i]>>a&1)
        for(int j=0;j<4;j++)if(i!=j && __builtin_popcountll(P[i][a][j])<2)
            dead|=flag(i,a);
    if(dead)return prove(rows,dead);
    for(int i=0;i<4;i++){
        unsigned incompatible[width]={};
        bool split=false;
        for(int x=0;x<alphabet;x++)if(U[i]>>x&1)
        for(int y=x+1;y<alphabet;y++)if(U[i]>>y&1){
            bool conflict=false;
            for(int j=0;j<4;j++)if(i!=j && __builtin_popcountll(P[i][x][j]&P[i][y][j])<2)
                conflict=true;
            if(conflict || cut(rows,i,x,y)){
                incompatible[x]|=1u<<y;
                incompatible[y]|=1u<<x;
                split=true;
            }
        }
        if(split){
            // Enumerate maximal sets free of certified pair conflicts.
            for(unsigned subset=U[i];subset;subset=(subset-1)&U[i]){
                if(__builtin_popcount(subset)<2)continue;
                unsigned blocked=0;
                for(unsigned t=subset;t;t&=t-1)blocked|=incompatible[__builtin_ctz(t)];
                if((blocked&subset) || (blocked|subset)!=U[i])continue;
                if(!prove(rows,Mask(blocked)<<bit(i,0)))return false;
            }
            return true;
        }
    }
    rank_tests++;
    int low=rank_of<71>(rows);
    if(rank_of<1000003>(rows)<=low)return true;
    used_long_search=true;
    for(int i=0;i<4;i++)for(int x=0;x<alphabet;x++)if(U[i]>>x&1)
    for(int y=x+1;y<alphabet;y++)if((U[i]>>y&1) && cut(rows,i,x,y,1200))
        return prove(rows,flag(i,x)) && prove(rows,flag(i,y));
    return false;
}
int main(){
    for(n=4;n<=5;n++){
        alphabet=2*n+1;
        vector<int> w(n);
        for(int j=0;j<n;j++)w[j]=n==4?j+1:1<<j;
        int total=0,bad=0;
        nodes=rank_tests=deep=0;
        for(int i=1;i<=35;i++)for(int j=i;j<=35;j++)for(int k=j;k<=35;k++){
            Row t{1,i,j,k};
            bool keep=true;
            for(int s:t){
                Row r=t;
                for(int &a:r)a=mag(a*inverse(s));
                sort(r.begin(),r.end());
                if(r<t)keep=false;
            }
            if(!keep)continue;
            ++total;

            vector<Row> rows;
            for(int a=-n;a<=n;a++)for(int b=-n;b<=n;b++)
            for(int c=-n;c<=n;c++)for(int d=-n;d<=n;d++){
                Row r{a,b,c,d};
                int sum=0;
                for(int l=0;l<4;l++){
                    int e=r[l];
                    if(e)sum+=t[l]*(e<0?-1:1)*w[abs(e)-1];
                    r[l]+=n;
                }
                if(sum%71==0)rows.push_back(r);
            }
            seen.clear();
            used_long_search=false;
            if(!prove(rows,0)){
                ++bad;
                cout<<"open "<<n<<" "<<i<<" "<<j<<" "<<k<<endl;
            }
            deep+=used_long_search;
        }
        cout<<n<<" letters, "<<total<<" charts, "<<nodes<<" states, "<<rank_tests
            <<" rank tests, "<<deep<<" charts needing long search, "<<bad<<" open"<<endl;
        assert(total==2109 && bad==0);
    }
}
