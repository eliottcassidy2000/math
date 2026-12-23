// Target-first port matching. Each bit has a witness on <=10 vertices
// or a witness after up to two additional rooted moves. See the companion note.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using I = int64_t;
constexpr int limit = 12000;
uint8_t seen[limit+1][limit/2+1];
int singles[512][9],lasts[512][9];

void add(int a,int u,int type){
    assert(a>0 && a%2 && a<=u);
    if(u<=limit) seen[u][a/2] |= type;
}
void extend(int a,int e,int u,int g,int depth){
    if(u>limit || depth==0)return;
    add(a,u,2);
    extend(a,0,2*u,g,depth-1);
    extend(a-e+u,g,2*u-g,g,depth-1);
    extend(a-e+u,a-e,a+u,a,depth-1);
}
void emit(int a,int e,int u,int g){
    add(a,u,1);
    extend(a,e,u,g,3);
}

// A tagged ordinary tournament C. Construct the converse of C with
// one extra root beating the tag set BEFORE taking converse.
void core(const string& code){
    int n=2,k=0,adj[9]{};
    while(n*(n-1)/2<int(code.size())) ++n;
    assert(n<=9 && n*(n-1)/2==int(code.size()));
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
        if(code[k++]=='1')adj[i]|=1<<j;else adj[j]|=1<<i;
    int all=(1<<n)-1;
    for(int s=1;s<=all;s++)for(int t=s;t;t&=t-1){
        int i=__builtin_ctz(t),r=s^(1<<i);
        int a=!r,b=!r;
        for(int j=r&adj[i];j;j&=j-1)a+=singles[r][__builtin_ctz(j)];
        for(int j=r&~adj[i];j;j&=j-1)b+=lasts[r][__builtin_ctz(j)];
        singles[s][i]=a;
        lasts[s][i]=b;
    }
    int g=accumulate(lasts[all],lasts[all]+n,0);
    int f[9][9]{};
    for(int s=1;s<all;s++)for(int t=s;t;t&=t-1){
        int i=__builtin_ctz(t),a=lasts[s][i];
        if(!a)continue;
        for(int v=all^s;v;v&=v-1){
            int j=__builtin_ctz(v);
            f[i][j]+=a*singles[all^s][j];
        }
    }
    int cost[9]{},linear[9]{},base=g;
    for(int i=0;i<n;i++){
        cost[i]=lasts[all][i];
        linear[i]=singles[all][i]-lasts[all][i];
        for(int j=0;j<n;j++){
            cost[i]+=f[i][j];
            linear[i]+=f[j][i];
        }
        base+=cost[i];
    }
    array<int,3> tab[512];
    tab[0]={g,0,base};
    emit(g,0,base,g);
    for(int w=1;w<=all;w++){
        int i=__builtin_ctz(w),r=w&(w-1);
        auto [a,e,u]=tab[r];
        a+=linear[i];
        for(int j=r;j;j&=j-1){
            int v=__builtin_ctz(j);
            a-=f[i][v]+f[v][i];
        }
        e+=singles[all][i];
        u-=cost[i];
        tab[w]={a,e,u};
        emit(a,e,u,g);
    }
}

// Return a simultaneous gcd and coefficient of a.
int bezout(int a,int b,int &x,int &y){
    if(!b){x=1;y=0;return a;}
    int d=bezout(b,a%b,y,x);
    y-=(a/b)*x;
    return d;
}

void report(I N,int angular,int L,int R){
    assert(N>=9 && N*R*R<=I(limit)*limit*10000);
    I ports=0,hits=0;
    I avail[2]{},ends[2]{},pairs[2]{};
    int example=0;
    for(int u=1;10000LL*u*u<=R*R*N;u++)if(10000LL*u*u>=L*L*N)
    for(int a=1;a<=u;a+=2){
        if(10*a<angular*u)continue;
        int x,y;
        if(bezout(a,2*u,x,y)!=1)continue;
        ++ports;
        for(int j=0;j<2;j++)avail[j]+=bool(seen[u][a/2]&(2*j+1));
        int b=int(((N*x)%(2*u)+2*u)%(2*u));
        if(!b||b*b>N)continue;
        I v=(N-I(a)*b)/(2*u);
        if(v<b||v>limit||10000*v*v>R*R*N||10000*v*v<L*L*N||10*b<angular*v||gcd(I(b),v)!=1)continue;
        assert(I(a)*b+2*u*v==N);
        ++hits;
        for(int j=0;j<2;j++){
            bool first=seen[u][a/2]&(2*j+1);
            bool second=seen[v][b/2]&(2*j+1);
            ends[j]+=first;
            pairs[j]+=first && second;
            if(!example && first && second && angular==5){
                cout<<"Example "<<N<<" = "<<a<<" * "<<b<<" + 2 * "<<u<<" * "<<v<<"\n";
                example=1;
            }
        }
    }
    cout<<N<<" "<<L<<" "<<R<<" "<<angular<<" "<<ports<<" "<<hits;
    for(int j=0;j<2;j++){
        assert(pairs[j]>=2*ends[j]-hits);
        cout<<"   "<<avail[j]<<" "<<ends[j]<<" "<<pairs[j];
    }
    cout<<"\n";
}

int main(){
    emit(1,1,1,1);
    emit(1,0,2,1);
    string code;
    while(cin>>code)core(code);
    cout<<"T L R angle/10 ports matched   available incident paired (base, then augmented)\n";
    for(I p:{1000003,5000011,10000019,20000003,30000001,32000011}){
        for(I i=2;i*i<=p;i++)assert(p%i!=0);
        for(I n:{p,7*p}){
            if(n<=I(limit)*limit)report(n,0,50,100);
            for(int l:{5,6,7})report(n,l,46,80);
        }
    }
}
