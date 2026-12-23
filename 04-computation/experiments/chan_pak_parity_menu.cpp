// Parity-specific profile menus. Reproduction command in chan-pak-parity-menu.md.
#include <algorithm>
#include <string>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
using I = long long;

void check(bool ok) {
    if (!ok) throw runtime_error("failed menu certificate");
}

// Ordinary core order, mask of b's wins, reversed ordinary pairs in lex order.
struct Core { int r, mask; I bits; };
struct Row { int h,t,e,k; Core core; };
auto key(const Row& p) { return make_tuple(p.h,p.t,p.e,p.k); }
vector<Row> rows, menu;
vector<Core> second;
int requested=-1;
bool shown=false;
void display(int t, int n, Core lo, Core hi){
    if(t==requested && !shown){
        cout<<"target, prefix, order, lower mask, bits, upper mask, bits: "
            <<t<<" "<<n<<" "<<lo.r<<" "<<lo.mask<<" "<<lo.bits<<" "
            <<hi.mask<<" "<<hi.bits<<endl;
        shown=true;
    }
}
constexpr int SMALL = 1000;
bool literal[SMALL] = {};
int tail[2][512][9], out[2][9], u[512], a[512], k[512];
#define EACH(i,mask) for (int left_##i=(mask),i;left_##i && (i=__builtin_ctz(left_##i),true);left_##i&=left_##i-1)

// For each ordinary tournament, compute the data of *all* tags by first/last DP.
void process(int r,I bits,bool collect=true){
    const int all=(1<<r)-1;
    check(3<=r && r<=9 && bits>=0 && !(bits>>(r*(r-1)/2)));
    for(int d=0;d<2;d++)fill(out[d],out[d]+r,0);
    for(int i=0,z=0;i<r;i++)for(int j=i+1;j<r;j++,z++){
        bool rev=(bits>>z)&1;
        int x=rev?j:i,y=rev?i:j;
        out[0][x]|=1<<y; out[1][y]|=1<<x;
    }
    for(int d=0;d<2;d++)for(int s=1;s<=all;s++)EACH(i,s){
        int rest=s^(1<<i), v=!rest;
        EACH(j,out[d][i]&rest)v+=tail[d][rest][j];
        tail[d][s][i]=v;
    }
    auto starts=tail[0][all], ends=tail[1][all];
    int h=accumulate(starts,starts+r,0);
    int f[9][9]={}, cost[9]={};
    for(int s=1;s<all;s++)EACH(i,s)if(tail[1][s][i])EACH(j,all^s)
        f[i][j]+=tail[1][s][i]*tail[0][all^s][j];
    int sink=0,source=0;
    a[0]=0;u[0]=0;k[0]=h;
    for(int i=0;i<r;i++){
        if(ends[i])sink|=1<<i;
        if(starts[i])source|=1<<i;
        cost[i]=ends[i]+accumulate(f[i],f[i]+r,0);
        u[0]+=cost[i];
    }
    bool reduced=find(out[1],out[1]+r,0)==out[1]+r;
    for(int w=0;w<=all;w++){
        if(w){
            int i=__builtin_ctz(w), v=w^(1<<i);
            u[w]=u[v]-cost[i];
            a[w]=a[v]+starts[i];
            int x=k[v]+starts[i]-ends[i];
            EACH(j,v)x-=f[i][j];
            EACH(j,all^w)x+=f[j][i];
            k[w]=x;
        }
        check(k[w]%2==1 && k[w]>=h);
        if((sink&w)==sink)continue;
        if(collect && reduced)for(int e=0;e<=1;e++)
            rows.push_back({h,u[w],e,k[w]-e*a[w],{r,w,bits}});
    }
    if(!collect)return;
    // Direct small cases, without a prefix. Require access in both directions.
    for(int w=0;w<=all;w++)if((w&source) && (w&sink)!=sink)
        for(int i=0;i<r;i++){
            int v=w^(1<<i);
            if((v&source) && (v&sink)!=sink && k[v]==k[w]+2 && k[w]<SMALL){
                literal[k[w]]=true;
                display(k[w],0,{r,w,bits},{r,v,bits});
            }
        }
}

bool near(Core lo,Core hi,int cap){
    int r=lo.r;
    if(hi.r!=r)return false;
    int x[9][9]={},y[9][9]={};
    for(int i=0,z=0;i<r;i++)for(int j=i+1;j<r;j++,z++){
        x[i][j]=(lo.bits>>z)&1;
        y[i][j]=(hi.bits>>z)&1; y[j][i]=1-y[i][j];
    }
    int p[9]; iota(p,p+r,0);
    do{
        int d=0;
        for(int i=0;i<r&&d<=cap;i++){
            d+=((lo.mask>>i)^(hi.mask>>p[i]))&1;
            for(int j=i+1;j<r;j++)d+=x[i][j]^y[p[i]][p[j]];
        }
        if(d<=cap)return true;
    }while(next_permutation(p,p+r));
    return false;
}

void choose(){
    sort(rows.begin(),rows.end(),[](const Row& p,const Row& q){
        return make_tuple(key(p),p.core.r,p.core.mask,p.core.bits)
            < make_tuple(key(q),q.core.r,q.core.mask,q.core.bits);
    });
    Row last{}; last.h=-1;
    int total=0,coprime=0;
    double mass=0; I bound=0;
    for(auto p:rows){
        if(key(last)==key(p))continue;
        if(p.h==last.h && p.t==last.t && p.e==last.e && p.k==last.k+2){
            total++;
            if(gcd(p.h,p.t)==1){
                coprime++; mass+=2*log1p(double(p.h)/(2*p.t+(1-p.e)*p.h))/p.h;
            }
            if(near(last.core,p.core,6)){
                menu.push_back(last); second.push_back(p.core);
                if(gcd(p.h,p.t)==1)bound+=400000000LL/(4*p.t+(3-2*p.e)*p.h);
            }
        }
        last=p;
    }
    cout<<"profiles, coprime, relative mass, same order within 6: "
        <<total<<" "<<coprime<<" "<<mass<<" "<<menu.size()<<endl;
    check(total==25128 && coprime==19999 && bound==1300048641 && menu.size()==22726);
    cout<<"rational lower bound times 10^8: "<<bound<<endl;
}

// Direct independent subset DP at a positive prefix. Used on individual controls.
int direct(Core q,int n){
    vector<int> prefix;
    for(int v=n;v;v>>=1)prefix.push_back(v&1);
    reverse(prefix.begin(),prefix.end());
    int m=prefix.size(), b=m+q.r, size=b+1;
    check(size<=16);
    vector<int> adj(size);
    for(int i=0;i<b;i++){
        bool win=i<m?prefix[i]:(q.mask>>(i-m))&1;
        if(win)adj[b]|=1<<i;else adj[i]|=1<<b;
    }
    for(int i=0,z=0;i<b;i++)for(int j=i+1;j<b;j++){
        bool rev=(i>=m)&&((q.bits>>z++)&1);
        adj[rev?j:i]|=1<<(rev?i:j);
    }
    vector<int> reach=adj;
    for(int i=0;i<size;i++)for(int j=0;j<size;j++)
        if((reach[j]>>i)&1)reach[j]|=reach[i];
    for(int r:reach)check(r==(1<<size)-1);
    vector<vector<int>> d(1<<size,vector<int>(size));
    for(int s=1;s<(1<<size);s++)EACH(i,s){
        int rest=s^(1<<i);
        d[s][i]=!rest;
        EACH(j,rest&adj[i])d[s][i]+=d[rest][j];
    }
    return accumulate(d.back().begin(),d.back().end(),0);
}
int P(int n){return n?P(n/2)+(n&1)*(n/2+((n/2)&1)):0;}
int value(Row q,int n){return q.k+(q.h+q.t)*n-q.h*P(n);}
void supplement(int h,int t,int e,int c,int x,I y,int z,I w,int n,int target){
    Core lo={9,x,y},hi={9,z,w};
    check(near(lo,hi,6));
    if(target==511379)check(!near(lo,hi,1));
    Row row={h,t,e,c,lo};
    for(Core q:{lo,hi}){
        process(9,q.bits,false);
        int v=q.mask;
        check(v>=0 && v<511 && u[v]==t && k[0]==h);
        int ends=0;
        for(int i=0;i<9;i++)if(!(v>>i&1))ends+=tail[1][511][i];
        check(ends>0);

        check(k[v]-e*a[v]==c);
        int m=e?1:2;
        check(direct(q,m)==value(row,m)+(c-row.k));
        c+=2;
    }
    check(n%2==e && value(row,n)==target);
    menu.push_back(row); second.push_back(hi);
}
int main(int argc,char**argv){
    const bool dump=(argc==2 && string(argv[1])=="--profiles");
    if(argc==2 && !dump)requested=stoi(argv[1]);
    string w;
    while(cin>>w){
        int r=3;while(r<=8 && r*(r-1)/2<int(w.size()))r++;
        check(r<=8 && r*(r-1)/2==int(w.size()));
        I mask=0;
        for(int i=0;i<int(w.size());i++){
            check(w[i]=='0'||w[i]=='1');
            if(w[i]=='0')mask|=1LL<<i;
        }
        process(r,mask);
    }
    choose();
    supplement(157,441,1,377,499,34360263684,487,34360263684,1053,511379);
    supplement(151,2241,0,605,240,4294967364,424,19331547148,7650,17975963);
    supplement(133,133,0,225,510,4295491588,509,58720266,343922,77370581);
    supplement(347,6286,1,5822,127,140320,127,138945540,14343,90786009);
    supplement(143,3875,0,3027,115,285474820,179,285474820,23906,95113249);
    // The remaining small lower heights, directly from adjacency matrices.
    auto pair=[](int target,int r,int x,I y,int z,I w){
        Core lo={r,x,y},hi={r,z,w};
        check(near(lo,hi,6));
        check(direct(lo,0)==target && direct(hi,0)==target+2);
        literal[target]=true;
        display(target,0,lo,hi);
    };
    pair(35,6,27,8192,13,0);
    pair(39,6,5,0,9,8192);
    pair(53,6,11,8192,9,8);
    pair(55,6,9,8,5,8192);
    pair(59,6,2,8,45,2056);
    pair(63,7,25,0,1,0);
    pair(83,6,3,8,30,8);
    pair(107,7,7,0,56,16);
    pair(147,7,107,524800,119,48);
    pair(165,7,44,16,18,16);
    pair(195,7,85,131584,58,16);
    const auto original=menu.size();
    supplement(219,5062,0,2749,220,8598454316,180,4164,30882,161265007);
    supplement(159,188,0,285,507,17196646426,509,34360524808,535682,164188615);
    supplement(297,297,0,497,509,17238589506,509,562036802,379386,183288701);
    if(dump){
        // All positive-prefix rows, before the height cutoff and bit table.
        check(menu.size()==22734);
        for(size_t i=0;i<menu.size();i++){
            auto& r=menu[i];
            Core b=second[i];
            cout<<"row "<<r.h<<" "<<r.t<<" "<<r.e<<" "<<r.k
                <<" "<<r.core.r<<" "<<r.core.mask<<" "<<r.core.bits
                <<" "<<b.mask<<" "<<b.bits<<"\n";
        }
        return 0;
    }
    constexpr int N=250000000;
    vector<int> p(N/9+10);
    for(int n=1;n<int(p.size());n++)p[n]=p[n/2]+(n&1)*(n/2+(n/2&1));
    vector<bool> seen(N/2);
    for(size_t i=0;i<menu.size();i++){
        if(i==original){
            const vector<int> expected={161265007,164188615,183288701};
            vector<int> missing;
            for(int x=SMALL+1;x<N;x+=2)if(!seen[x/2])missing.push_back(x);
            check(missing==expected);
            cout<<"before final three pairs, missing above 1000:";
            for(int x:missing)cout<<" "<<x;
            cout<<endl;
        }
        const auto& row=menu[i];
        check(row.t>=9 && row.k>=0);
        for(int n=row.e?1:2;row.k+n*row.t<=N;n+=2){
            I v=row.k+I(n)*(row.h+row.t)-I(row.h)*p[n];
            check(v>0 && (v&1));
            if(v<N){
                seen[v/2]=true;
                if(v==requested)display(int(v),n,row.core,second[i]);
            }
        }
    }
    int missed=0, small=0;
    for(int x=23;x<N;x+=2)if(!seen[x/2]){
        if(x<SMALL && literal[x]){small++; continue;}
        if(missed<40)cout<<"missing "<<x<<endl;
        missed++;
    }
    cout<<"small "<<small<<", missed "<<missed<<endl;
    check(!missed && small==69);
    if(requested!=-1)check(shown);
}
