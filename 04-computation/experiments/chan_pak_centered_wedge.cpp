// Centered witnesses from rooted tournaments. Feed gentourng -q, orders 3..9.
// The counts refer to distinct port coordinates, never to labelled copies.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

constexpr int M = 2000000, R = 7*M;
using Port = pair<int,int>; // (u,h), sorted on u
vector<Port> ports{{1,1}};
bool present[8000][4000], small[234], composite[M+1];

void require(bool b, const char* s) { if (!b) throw runtime_error(s); }

bool strong(int n, const int* A) {
    for (int backwards : {0,1}) {
        int seen=1, old=0;
        while (seen!=old) {
            old=seen;
            for (int j=0;j<n;j++) {
                if (backwards) {
                    if (A[j]&seen) seen |= 1<<j;
                } else if (seen>>j&1) seen |= A[j];
            }
        }
        if (seen!=(1<<n)-1) return false;
    }
    return true;
}

void read_board(const string& code) {
    int n=1;
    while (n*(n-1)/2<int(code.size())) n++;
    require(n>=3 && n<=9 && n*(n-1)/2==int(code.size()),"order");
    int A[9]{}, pos=0;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) {
        char c=code[pos++];
        require(c=='0'||c=='1',"bad arc");
        if (c=='1') A[i]|=1<<j;
        else A[j]|=1<<i;
    }
    if (!strong(n,A)) return;
    // H[mask] includes the empty path. B[mask][i] counts starts at i.
    int H[512], B[512][9], m=1<<n;
    H[0]=1;
    for (int i=1;i<m;i++) {
        int s=0;
        for (int t=i;t;t&=t-1) {
            int j=__builtin_ctz(t),x=i^(1<<j),f=!x;
            for (int y=x&A[j];y;y&=y-1) f+=B[x][__builtin_ctz(y)];
            B[i][j]=f;
            s+=f;
        }
        H[i]=s;
    }
    int h=H[m-1], k=0, u[9]{};
    if (h<234) small[h]=true;
    for (int i=0;i<m;i++) {
        int g=H[m-1-i];
        k+=g*H[i];
        for (int t=i;t;t&=t-1) {
            int j=__builtin_ctz(t);
            u[j]+=g*B[i][j];
        }
    }
    if (gcd(h,k)!=1) return; // sufficient for G=1
    for (int i=0;i<n;i++) if (gcd(h,u[i])==1) {
        require(h<=u[i] && h%2==1 && u[i]<8000,"port bounds");
        ports.emplace_back(u[i],h);
    }
}

void report(const vector<int>& f, int t, const string& label) {
    cout<<label<<" multiplier "<<t<<'\n';
    int lastmiss=0, oddmiss=0;
    for (int i=1;i<=M;i+=2) if (!f[t*i]) {
        oddmiss=i;
        if (!composite[i]) lastmiss=i;
    }
    cout<<"last missing prime "<<lastmiss<<", odd "<<oddmiss<<'\n';
    for (int low : {227,401,3463,10000,24945,100000,1000000}) {
        int at=0,least=1000000000, count=0;
        for (int p=low;p<=M;p++) if (!composite[p]) {
            ++count;
            if (f[t*p]<least) least=f[t*p], at=p;
        }
        cout<<low<<".."<<M<<" primes "<<count<<" min "<<least<<" at "<<at<<'\n';
    }
}

// A unit Cramer step. A mask table performs the simultaneous second lookup.
void joint() {
    vector<int> last(M+1), ways(M+1);
    int id=0;
    for (auto [u,h]:ports) {
        ++id;
        for (auto [v,b]:ports) {
            if (2*u*v>M || v>1400) break;
            int p=2*u*v+h*b;
            if (p>M || last[p]==id) continue;
            for (int t:{1,-1}) {
                int V=7*v+h*t, B=7*b-2*u*t;
                if (V<=0 || V>=8000 || B<=0 || B>V || !present[V][B/2]) continue;
                require(7*p==h*B+2*u*V && b*V-B*v==t*p,"Cramer");
                last[p]=id;
                ++ways[p];
                if (ways[p]==1 && (p==227 || p==1000003 || p==1956653))
                    cout<<"example "<<p<<" (h,u,b,v,B,V,t) "<<h<<' '<<u<<' '
                        <<b<<' '<<v<<' '<<B<<' '<<V<<' '<<t<<'\n';
                break;
            }
        }
    }
    report(ways,1,"shared left");
    for (int n=1;n<=M;n+=2) {
        if (n>=11177) require(ways[n]>=1,"joint odd");
        if (composite[n]) continue;
        if (n>=227) require(ways[n]>=1,"joint prime");
        if (n>=24945) require(ways[n]>=35,"joint prime minimum");
    }
}

// All right ports, thin the left only to reduce the cost of the certificate.
// b>u makes the crossed entry (b,u) impossible, so each hit is a strict minor.
void wedge() {
    vector<int> ways(R+1);
    int l=0;
    for (auto [u,h]:ports) {
        if (u>1730) break;
        if (u>260 && h<u-2 && h%11!=1) continue;
        ++l;
        for (auto [v,b]:ports) {
            if (2*u*v>R) break;
            int n=2*u*v+h*b;
            if (b>u && n<=R) ++ways[n];
        }
    }
    cout<<"left sample "<<l<<'\n';
    report(ways,1,"strict wedge");
    report(ways,7,"strict wedge");
    for (int n=233;n<=R;n+=2) require(ways[n]>=2,"wedge odd");
    for (int p=401;p<=M;p+=2) if (!composite[p])
        for (int n:{p,7*p}) {
            int64_t a=ways[n];
            require(a*a*a>=n,"prime cube root");
        }
}

pair<int,int64_t> apex(int v) {
    int b=1, a=0, d=0;
    int64_t A=0,B=0,T=0,W=1;
    for (int x=v-1;x;x>>=1) {
        if (x&1) b+=a+d;
        d=1-(x&1);
        a=2*a+d;
        T=2*(T+(x&1)*(A+B));
        A=3*A+d*W;
        B=B+d*W;
        W*=2;
    }
    return {b,2*W+T};
}

// The canonical right partner is the converse of the apex on the low-first
// complement of v-1. Enumerate distinct v, counting each target at most once per v.
void binary() {
    vector<int> ways(R+1), last(R+1);
    for (int v=3;v<=1400001;v+=2) {
        auto [b,k]=apex(v);
        if (gcd(b,v)!=1 || gcd<int64_t>(b,k)!=1) continue;
        for (auto [u,h]:ports) {
            if (2LL*u*v>R) break;
            int n=h*b+2*u*v;
            if (n<=R && last[n]!=v) {
                ++ways[n];
                last[n]=v;
            }
        }
    }
    report(ways,1,"binary");
    report(ways,7,"binary");
    for (int n=4055;n<=R;n+=2) require(ways[n]>=1,"binary odd");
    for (int p=3463;p<=M;p+=2) if (!composite[p]) {
        require(ways[p]>=1 && ways[7*p]>=1,"binary prime");
        if (p>=1000000) require(ways[p]>=60 && ways[7*p]>=57,"binary million");
    }
}

// Intact one-apex input. Encode the word by v-1 but use (H,K) rather than (H,v).
void intact() {
    vector<unsigned char> hit(R+1);
    for (int v=3;v<=32767;v+=2) {
        auto [b,k]=apex(v);
        if (gcd<int64_t>(b,k)!=1) continue;
        for (auto [u,h]:ports) {
            if (2*u*k>R) break;
            auto n=h*b+2*u*k;
            if (n<=R) hit[n]=1;
        }
    }
    int total=0, success=0;
    for (int p=23;p<=M;p+=2) if (!composite[p]) {
        total++;
        success+=hit[p] && hit[7*p];
    }
    cout<<"both targets separately with an intact block "<<success<<" / "<<total<<'\n';
    require(success==110540 && total==148925,"intact count");
}

// Comparison tables for three successive octal digits, in row-major order.
// Emit counts before looking for agreement at the current digit.
void comparisons(int n) {
    using Matrix = array<array<int,8>,8>;
    array<Matrix,3> hist{};
    for (auto [u,h]:ports) {
        int lo=max({3,h/2+1,(n+2*u+h-1)/(2*u+h)})|1;
        int hi=n/(2*u);
        for (int v=lo;v<=hi;v+=2) {
            int r=n-2*u*v;
            if (r%h) continue;
            int c=r/h;
            if (!c || gcd(c,v)>1) continue;
            auto [b,f]=apex(v);
            if (gcd<int64_t>(b,f)>1) continue;
            int e=(b-c)/2;
            if (e< -256 || e>=256) continue;
            int x=b/2,y=c/2;
            for (auto& table:hist) {
                ++table[x%8][y%8];
                if (x%8!=y%8) break;
                x/=8;
                y/=8;
            }
        }
    }
    for (const auto& table:hist) {
        cout<<n;
        for (const auto& row:table)
            for (int a:row) cout<<' '<<a;
        cout<<'\n';
    }
}

int main(int argc,char** argv) {
    string code;
    while (cin>>code) read_board(code);
    sort(ports.begin(),ports.end());
    ports.erase(unique(ports.begin(),ports.end()),ports.end());
    if (argc!=1) {
        require(argc==2 && string(argv[1])=="--comparisons","unknown mode");
        require(ports.size()==698497 && ports.back().first==7963,"library");
        for (int p:{1000003,7000021,1956653,13696571}) comparisons(p);
        return 0;
    }
    cout<<"ports "<<ports.size()<<", largest second "<<ports.back().first<<'\n';
    require(ports.size()==698497 && ports.back().first==7963,"library");
    for (auto [u,h]:ports) present[u][h/2]=true;
    composite[1]=true;
    for (int i=2;i<=M;i++) if (!composite[i])
        for (int j=i+i;j<=M;j+=i) composite[j]=true;
    for (int n=23;n<=231;n+=2) require(small[n],"direct small control");
    require(!small[7] && !small[21],"hostiles");
    cout<<flush;
    intact();
    joint();
    cout<<flush;
    binary();
    cout<<flush;
    wedge();
    cout<<"all checks passed\n";
}
