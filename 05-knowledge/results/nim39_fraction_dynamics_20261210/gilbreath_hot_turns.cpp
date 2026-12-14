// c++ -O3 -std=c++17 gilbreath_hot_turns.cpp -o /tmp/hot-turns
// /tmp/hot-turns 10000000
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using U = uint64_t;

vector<int> primes(int limit) {
    vector<int> p;
    int base = 50000, block = 1<<17;
    vector<unsigned char> small(base+1,1), keep(block);
    vector<int> sieve;
    for (int d=3;d<=base;d+=2) if (small[d]) {
        sieve.push_back(d);
        for (int v=d*d;v<=base;v+=2*d) small[v]=0;
    }
    for (long long lo=3; lo<=limit;lo+=2*block) {
        fill(keep.begin(), keep.end(), 1);
        for (long long d:sieve) {
            if (d*d>=lo+2*block) break;
            long long j=max(d*d,(lo+d-1)/d*d);
            if (!(j&1)) j+=d;
            for (;j<lo+2*block;j+=2*d) keep[(j-lo)/2]=0;
        }
        for (int j=0;j<block && lo+2*j<=limit;j++) if (keep[j]) p.push_back(lo+2*j);
    }
    return p;
}

struct Stats {
    int z=0, streak=0, longest=0, paid=0, last=0, dir=0, z3=0;
    int runs=0,positive=0,bank=0,partial=0;
    int filtered(int t) const {
        return partial+(t>=3?((last^bank^(bank>>1))&1):0);
    }
};

// Test the three-tap identity by reading Qf directly on all short paths.
void filter_test() {
    int cases=0;
    for (int t=3;t<=8;t++) for (int f=0;f<(1<<(t+2));f++) {
        int rows[10],q[10];
        rows[0]=f;
        q[0]=f^(f>>1)^(f>>2);
        for (int j=1;j<=t;j++) {
            rows[j]=rows[j-1]^(rows[j-1]>>1);
            q[j]=q[j-1]^(q[j-1]>>1);
        }
        for (int path=0;path<(1<<t);path++) {
            int l=0, prev=(path>>(t-1))&1;
            int a[10],turn[10],direct[10];
            for (int j=t;j>0;j--) {
                int d=(path>>(j-1))&1;
                turn[j]=d!=prev;
                a[j]=(rows[j]>>(l+prev))&1;
                if (j>=3) direct[j]=(q[j-2]>>(l+prev))&1;
                l+=1-d;
                prev=d;
            }
            for (int j=3;j<=t;j++)
                assert(direct[j]==(a[j]^a[j-2]^((1-turn[j])*a[j-1])));
            ++cases;
        }
    }
    cout<<"binary filter cases "<<cases<<"\n";
}

// The prefix sums of the positive symmetric valley, in half units.
void wheel_test() {
    auto ps=primes(500);
    for (int p:ps) {
        vector<int> seen(p);
        for (int r=0;r<p;r++) {
            int s=270*r*r+480*r;
            for (int v:{s,s+190+180*r,s+439+360*r}) {
                seen[v%p]=1;
                seen[(190+p-v%p)%p]=1;
            }
        }
        assert(count(seen.begin(),seen.end(),0)>0);
    }
    cout<<"odd wheel primes through 500 "<<ps.size()<<"\n";
}
struct Mark {
    int x=-1,t=0,h=0;
    Stats s;
    bool earlier(const Mark& m) const {
        return m.x<0 || x+t<m.x+m.t || (x+t==m.x+m.t && t<m.t);
    }
};

struct Records {
    U count=0;
    Mark deepest,first,twice,excess,ratio,run,most,three,filtered,runs;
    void observe(const Mark& a) {
        ++count;
        int z=a.s.z,c=a.s.paid;
        if (a.t>deepest.t || (a.t==deepest.t && a.earlier(deepest))) deepest=a;
        if (z>c && a.earlier(first)) first=a;
        if (z>2*c && a.earlier(twice)) twice=a;
        if (z-c>excess.s.z-excess.s.paid ||
            (z-c==excess.s.z-excess.s.paid && a.earlier(excess))) excess=a;
        int diff=z*ratio.s.paid-ratio.s.z*c;
        if (diff>0 || (diff==0 && a.earlier(ratio))) ratio=a;
        if (a.s.longest>run.s.longest ||
            (a.s.longest==run.s.longest && a.earlier(run))) run=a;
        if (z>most.s.z || (z==most.s.z && a.earlier(most))) most=a;
        if (a.s.z3>three.s.z3 || (a.s.z3==three.s.z3 && a.earlier(three))) three=a;
        int f=a.s.filtered(a.t);
        assert(f<=3*(a.s.runs+a.s.positive));
        diff=f*filtered.s.paid-filtered.s.filtered(filtered.t)*c;
        if (diff>0 || (diff==0 && a.earlier(filtered))) filtered=a;
        diff=a.s.runs*runs.s.paid-runs.s.runs*c;
        if (diff>0 || (diff==0 && a.earlier(runs))) runs=a;
    }
};

void show(const vector<int>& p, const string& name, const Mark& a) {
    if (a.x<0) return;
    vector<vector<int>> rows(1);
    for (int i=a.x; i<a.x+a.t+1; i++) rows[0].push_back((p[i+1]-p[i])/2);
    for (int t=1;t<=a.t;t++) {
        vector<int> r;
        auto& u=rows.back();
        for (int i=1;i<int(u.size());i++) r.push_back(abs(u[i]-u[i-1]));
        rows.push_back(r);
    }
    int z=0,streak=0,longest=0,z3=0,c=0,w=0,wz=0,y=0,prev=-1,paid=0;
    string dirs,flags;
    vector<int> bits(a.t+1), turns(a.t+1);
    assert(rows.back()[0]==a.h);
    for (int t=a.t;t>0;t--) {
        int left=rows[t-1][y],right=rows[t-1][y+1];
        int d=(left<right),m=min(left,right),h=abs(left-right);
        assert(h>=2);
        bool turn=prev>=0 && d!=prev,unpaid=turn && (h%2) && !m;
        int bit=(turn?max(left,right):m)%2;
        bits[t]=bit;
        turns[t]=turn;
        int wt=__builtin_popcount(unsigned(t^(2*t)))/2;
        c+=bit;
        w+=bit*wt;
        wz+=unpaid*wt;
        z+=unpaid;
        z3+=unpaid && h==3;
        paid+=m;
        streak=unpaid?streak+1:0;
        longest=max(longest,streak);
        dirs+=d?'L':'R';
        flags+=unpaid?'Z':m?'+':'.';
        prev=d;
        y+=d;
    }
    assert(z==a.s.z && z3==a.s.z3 && longest==a.s.longest && paid==a.s.paid);
    assert(rows[0][y]-a.h==paid);
    int runs=0,filtered=0;
    for (int i=0;i<a.t;i++) runs+=flags[i]=='Z' && (!i || flags[i-1]!='Z');
    for (int j=3;j<=a.t;j++)
        filtered+=bits[j]^bits[j-2]^((1-turns[j])*bits[j-1]);
    assert(filtered==a.s.filtered(a.t) && runs==a.s.runs);
    cout<<name<<" x,t,h "<<a.x<<" "<<a.t<<" "<<a.h
        <<" primes "<<p[a.x]<<".."<<p[a.x+a.t+1]
        <<" seed "<<p[a.x+y]<<"->"<<p[a.x+y+1]
        <<" paid Z Z3 streak C W WZ "<<paid<<" "<<z<<" "<<z3<<" "<<longest
        <<" "<<c<<" "<<w<<" "<<wz<<" P R filtered "<<a.s.positive
        <<" "<<runs<<" "<<filtered<<"\n";
    cout<<dirs<<"\n"<<flags<<"\n";
}

int main(int argc,char** argv) {
    int limit=argc>1?stoi(argv[1]):10000000;
    if (limit<1000 || limit>2000000000) throw invalid_argument("limit 1000 to 2,000,000,000");
    filter_test();
    wheel_test();
    vector<int> p=primes(limit);
    int N=int(p.size())-1;
    constexpr int chunk=2048,cap=512;
    array<Records,3> groups;
    vector<Stats> stats(chunk+cap);
    vector<int> row(chunk+cap);
    for (int l=0;l<N;l+=chunk) {
        int len=min(N-l,chunk+cap);
        for (int i=0;i<len;i++) {
            stats[i]=Stats();
            row[i]=(p[l+i+1]-p[l+i])/2;
        }
        for (int t=1;t<=cap && t<len;t++) {
            bool hot=false;
            for (int i=0;i<len-t;i++) {
                int left=row[i],right=row[i+1];
                int h=abs(left-right);
                row[i]=h;
                if (h<2) continue;
                hot=true;
                int dir=left<right;
                Stats s=stats[i+dir];
                bool turn=t>=2 && dir!=s.dir;
                bool unpaid=turn && !s.last && (max(left,right)%2);
                int bit=(s.last&1)^(turn && (max(left,right)&1));
                if (t>=4) s.partial+=bit^(s.bank>>1)^(!turn && (s.bank&1));
                s.bank=((s.bank&1)<<1)+bit;
                s.z+=unpaid;
                s.z3+=unpaid && max(left,right)==3;
                s.runs+=unpaid && !s.streak;
                s.streak=unpaid?s.streak+1:0;
                s.longest=max(s.longest,s.streak);
                s.dir=dir;
                s.last=min(left,right);
                s.paid+=s.last;
                s.positive+=s.last>0;
                stats[i]=s;
                if (i<chunk) {
                    if (t==cap) throw runtime_error("unresolved hot cell at scan cap");
                    if (!s.paid || s.paid>65535) throw runtime_error("payment out of range");
                    groups[min(h,4)-2].observe({l+i,t,h,s});
                }
            }
            if (!hot) break;
        }
    }
    cout<<"odd primes "<<N+1<<" last "<<p.back()<<"\n";
    for (int i=0;i<3;i++) {
        auto& a=groups[i];
        cout<<"height "<<i+2<<(i==2?"+":"")<<" count "<<a.count<<"\n";
        show(p,"deepest",a.deepest);
        show(p,"first",a.first);
        show(p,"twice",a.twice);
        show(p,"excess",a.excess);
        show(p,"ratio",a.ratio);
        show(p,"run",a.run);
        show(p,"most",a.most);
        show(p,"three",a.three);
        show(p,"filtered",a.filtered);
        show(p,"runs",a.runs);
    }
}
