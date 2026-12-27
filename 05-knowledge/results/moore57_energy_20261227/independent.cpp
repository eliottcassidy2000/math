// Independent subsets of a path and of a cycle, with displacements in (Z/4473)^2.
#include <bitset>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
constexpr int M=4473;
using Board=vector<bitset<M>>;
int reduce(long long x) { return (x%M+M)%M; }

void add(Board &dst, const Board &src, int a, int b) {
    for (int i=0;i<M;++i){
        const auto &r=src[(i+M-b)%M];
        dst[i]|=(r<<a)|(r>>(M-a));
    }
}
void report(const Board &dst,int n,const char *label) {
    int p=0,s=0;
    for (int i=0;i<M;++i) s+=dst[i].count();
    for (int i=0;i<M/3;++i)
        p+=(dst[i]|dst[i+M/3]|dst[i+M*2/3]).count();
    cout<<n<<" "<<label<<" missing "<<M*M-s<<" projected missing "<<M*M/3-p<<'\n';
}

int main(){
    int inv=1;
    while(20*inv%M!=1) ++inv;
    // P[d] for paths beginning with d and Q[d] for the prefix one step shorter.
    Board P[2]={Board(M),Board(M)}, Q[2]={Board(M),Board(M)};
    P[0][0][0]=Q[0][0][0]=P[1][0][M-2]=true;
    int a=M-2,b=0;
    for(int n=2;n<=72;++n){
        int aa=reduce(1LL*inv*(25*a-225*b));
        b=reduce(1LL*inv*(-a+25*b));
        a=aa;
        for(int d=0;d<2;++d) {
            Board r=P[d];
            add(r,Q[d],a,b);
            Q[d].swap(P[d]);
            P[d].swap(r);
        }
        Board path=P[0],cycle=P[0];
        add(path,P[1],0,0);
        add(cycle,Q[1],0,0);
        bool done=true;
        for(int i=0;i<M;++i){
            if ((cycle[i]&~path[i]).any()) throw logic_error("boundary");
            if (!cycle[i].all()) done=false;
        }
        if (n>=34 || n==29){
            report(path,n,"path");
            report(cycle,n,"cycle");
            if(n==42) for (int i=0;i<M;++i) if(!cycle[i].all())
                for(int j=0;j<M;++j) if(!cycle[i][j]) cout<<"cycle hole "<<j<<" "<<i<<"\n";        }
        if (done) return 0;
    }
    throw logic_error("not saturated");
}
