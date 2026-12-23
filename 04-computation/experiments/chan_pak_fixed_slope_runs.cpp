// See research/chan-pak-fixed-slope-runs.md. Input: gentourng -q 9
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

constexpr int R=9, ALL=(1<<R)-1;
using Mask=uint64_t;
struct Core { Mask rev; int tags; };
void check(bool ok){if(!ok)throw runtime_error("failed fixed-slope certificate");}

struct Run {
    int slope, lo, hi;
    vector<vector<Core>> entries;
    Run(int s,int l,int h):slope(s),lo(l),hi(h),entries((h-l)/2+1){}
};
vector<Run> runs={{6905,5313,5839},{6035,4601,5059},{6000,4901,5055},{6375,5057,5407}};
int index_of_slope[6906];

#define EACH(i,m) for(int rem_##i=(m),i;rem_##i && (i=__builtin_ctz(rem_##i),true);rem_##i&=rem_##i-1)

// Data on the ordinary core. Vary all 512 choices of the vertices b beats.
void collect(Mask rev){
    int side[2][R]={};
    for(int i=0,z=0;i<R;i++)for(int j=i+1;j<R;j++,z++){
        bool r=(rev>>z)&1;
        int x=r?j:i, y=r?i:j;
        side[0][x]|=1<<y;
        side[1][y]|=1<<x;
    }
    int dp[2][ALL+1][R];
    for(int d=0;d<2;d++)for(int m=1;m<=ALL;m++)EACH(i,m){
        int t=m^(1<<i), count=!t;
        EACH(j,t&side[d][i])count+=dp[d][t][j];
        dp[d][m][i]=count;
    }
    auto starts=dp[0][ALL], ends=dp[1][ALL];
    int h=accumulate(starts,starts+R,0);
    int f[R][R]={},cost[R]={};
    for(int m=1;m<ALL;m++)EACH(i,m)if(dp[1][m][i])EACH(j,ALL^m)
        f[i][j]+=dp[1][m][i]*dp[0][ALL^m][j];
    int S[ALL+1],K[ALL+1], terminal=0;
    S[0]=K[0]=h;
    for(int i=0;i<R;i++){
        if(ends[i]) terminal|=1<<i;
        cost[i]=ends[i]+accumulate(f[i],f[i]+R,0);
        S[0]+=cost[i];
    }
    for(int w=0;w<ALL;w++){
        if(w){
            int i=__builtin_ctz(w),v=w^(1<<i);
            S[w]=S[v]-cost[i];
            int x=K[v]+starts[i]-ends[i];
            EACH(j,v)x-=f[i][j];
            EACH(j,ALL^w)x+=f[j][i];
            K[w]=x;
        }
        if((w&terminal)==terminal || S[w]>6905)continue;
        int j=index_of_slope[S[w]];
        if(j<0)continue;
        auto &run=runs[j];
        int x=K[w];
        if(x<run.lo || x>run.hi)continue;
        check(x%2==1);
        auto &v=run.entries[(x-run.lo)/2];
        v.push_back({rev,w});
    }
}

// Directly reconstruct a tournament. Prefix length m+1, b beats only
// the first prefix site. The remaining vertices are the ordinary core and b.
vector<int> graph(Core q,int m){
    int p=m+1, b=p+R;
    vector<int> a(b+1);
    for(int i=0;i<p;i++){
        for(int j=i+1;j<b;j++)a[i]|=1<<j;
        a[i==0?b:i]|=1<<(i==0?i:b);
    }
    for(int i=0,z=0;i<R;i++){
        bool win=(q.tags>>i)&1;
        a[win?b:p+i]|=1<<(win?p+i:b);
        for(int j=i+1;j<R;j++,z++){
            bool rev=(q.rev>>z)&1;
            a[p+(rev?j:i)]|=1<<(p+(rev?i:j));
        }
    }
    return a;
}

int direct(Core q,int m){
    auto adj=graph(q,m);
    int n=adj.size(),all=(1<<n)-1;
    vector<int> reach=adj;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        if((reach[j]>>i)&1)reach[j]|=reach[i];
    for(int v:reach)check(v==all);
    vector<int> dp((all+1)*n);
    for(int s=1;s<=all;s++)EACH(i,s){
        int t=s^(1<<i),v=!t;
        EACH(j,t&adj[i])v+=dp[t*n+j];
        dp[s*n+i]=v;
    }
    return accumulate(dp.end()-n,dp.end(),0);
}

// Search ordinary relabelings recursively. Returns the upper core
// already aligned to the lower one.
struct Match{
    Core a,b;
    int x[R][R]={},y[R][R]={},p[R];
    Match(Core l,Core u):a(l),b(u){
        for(int i=0,z=0;i<R;i++)for(int j=i+1;j<R;j++,z++){
            x[i][j]=(l.rev>>z)&1;
            y[i][j]=(u.rev>>z)&1; y[j][i]=1-y[i][j];
        }
    }
    bool align(int i,int free,int cap){
        if(i==R)return true;
        EACH(j,free){
            int d=((a.tags>>i)^(b.tags>>j))&1;
            for(int k=0;k<i;k++)d+=x[k][i]^y[p[k]][j];
            if(d>cap)continue;
            p[i]=j;
            if(align(i+1,free^(1<<j),cap-d))return true;
        }
        return false;
    }
    Core output(){
        Core z={0,0};
        for(int i=0,k=0;i<R;i++){
            z.tags|=((b.tags>>p[i])&1)<<i;
            for(int j=i+1;j<R;j++,k++)z.rev|=Mask(y[p[i]][p[j]])<<k;
        }
        return z;
    }
};

void certify(Run &run,bool dump){
    int worst=0;
    Core prev{};
    for(int x=run.lo;x<=run.hi;x+=2){
        auto &v=run.entries[(x-run.lo)/2];
        check(!v.empty());
        Core chosen=v.front();
        if(x!=run.lo){
            bool found=false;
            for(int cap=6;cap<=12&&!found;cap++)for(auto q:v){
                Match match(prev,q);
                if(!match.align(0,ALL,cap))continue;
                chosen=match.output(); found=true;break;
            }
            check(found);
            int edits=__builtin_popcountll(prev.rev^chosen.rev)+__builtin_popcount(prev.tags^chosen.tags);
            check(edits>0);
            worst=max(worst,edits);
        }
        for(int m:{1,2})check(direct(chosen,m)==(run.slope<<m)+x);
        if(dump)cout<<"core "<<run.slope<<" "<<x<<" "<<chosen.rev<<" "<<chosen.tags<<"\n";
        prev=chosen;
    }
    check(worst<=10);
    cout<<run.slope<<" ["<<run.lo<<","<<run.hi<<"] "<<run.entries.size()<<" odd counts, max edits "<<worst<<endl;
}

int main(int argc,char**argv){
    fill(begin(index_of_slope),end(index_of_slope),-1);
    for(int j=0;j<int(runs.size());j++)index_of_slope[runs[j].slope]=j;
    string w;
    while(cin>>w){
        check(w.size()==36);
        Mask bits=0;
        for(int i=0;i<36;i++){
            check(w[i]=='0'||w[i]=='1');
            if(w[i]=='0')bits|=Mask(1)<<i;
        }
        collect(bits);
    }
    for(auto &run:runs)certify(run,argc==2&&string(argv[1])=="--dump");
    Core a={34363456,446},b={34498435140LL,444};
    check(direct(a,0)==11081 && direct(b,0)==11277);
    for(int m:{1,2}){
        check(direct(a,m)==(6905<<m)+5313);
        check(direct(b,m)==(6905<<m)+5315);
    }
    for(int i=0;i<5;i++){
        int x=4915+32*i,y=5223+34*i;
        check(17*6000==16*6375 && 17*x==16*y-13);
        check(4901<=x && x+2<=5055 && 5057<=y && y+2<=5407);
    }
}
