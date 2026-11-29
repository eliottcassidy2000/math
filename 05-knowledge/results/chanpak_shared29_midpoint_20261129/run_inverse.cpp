// Exhaust the run-bounded P/K words of the flat 161/163 seed.
// Compile with clang++ -O3 -std=c++17. Last P,K run widths are solved by valuation.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>

using I = __int128_t;
constexpr int G = 59;
struct State { I h,u; int e; };
struct Search {
    I target;
    int n, limit;
    unsigned long long prefixes=0, attempted=0, solutions=0;
    std::array<unsigned long long,20> classes{},hits{};
    std::string path;
    static I pow2(int k){return I(1)<<k;}
    static int valuation(I x) {
        auto low=static_cast<unsigned long long>(x);
        return low ? __builtin_ctzll(low) : 64+__builtin_ctzll(static_cast<unsigned long long>(x>>64));
    }
    static State block(State s, bool k, int len) {
        I t=pow2(len);
        if(!k) return {s.h,s.u*t,0};
        return {s.h-s.e-s.u+2*G+t*(s.u-G),G+t*(s.u-G),G};
    }
    void suffix(State s, int left, int used) {
        // Prefix is empty or ends in K. Include exactly one final P^b K^a.
        if(left<2 || used+2>limit) return;
        ++classes[used+2];
        I total=s.h+2*G+(s.u<<left)-target;
        if(total<=0) return;
        int v=valuation(total),w=valuation(s.u);
        int proposals[]={v, left+w-v, (left+w)/2};
        for(int j=0;j<3;++j) {
            int a=proposals[j], b=left-a;
            if(a<1 || b<1 || (j>0 && a==proposals[0]) || (j==2 && a==proposals[1])) continue;
            if((s.u<<b)+(I(G)<<a)==total) {
                ++hits[used+2];
                std::cout<<"hit "<<path<<std::string(b,'P')<<std::string(a,'K')<<"\n";
            }
        }
    }
    void visit(State s, int left, int used, bool last_k) {
        if(left<2 || used+2>limit) return;
        if(last_k) suffix(s,left,used);
        // Each additional prefix must still leave at least P,K.
        if(used+3>limit) return;
        bool next_k=!last_k;
        int maxlen=left-2;
        size_t old=path.size();
        for(int k=1;k<=maxlen;++k) {
            path.push_back(next_k?'K':'P');
            visit(block(s,next_k,k),left-k,used+1,next_k);
        }
        path.resize(old);
    }
    void completions(State s,int remaining,std::uint64_t prefix) {
        ++prefixes;
        I goal=target-s.h;
        if(goal<=0) return;
        I min=std::max(pow2(remaining-1),(goal+s.u-1)/s.u);
        I max=std::min(pow2(remaining)-1,goal/(s.u-G));
        for(I y=min;y<=max;++y) {
            if((goal-s.u*y)%G) continue;
            ++attempted;
            State trial=s;
            for(I z=y;z;z>>=1) trial=block(trial,z&1,1);
            if(trial.h==target) {
                ++solutions;
                std::cout<<"exact prefix/suffix address "<<prefix<<" "
                         <<static_cast<unsigned long long>(y)<<"\n";
            }
        }
    }
    void half(State s,int d,int t,int used,bool last,std::uint64_t word) {
        if(d==t) { completions(s,n-t,word); return; }
        if(used==limit) {
            const int length=t-d;
            if(last) word|=((std::uint64_t(1)<<length)-1)<<d;
            completions(block(s,last,length),n-t,word);
            return;
        }
        half(block(s,false,1),d+1,t,used+int(last),false,word);
        half(block(s,true,1),d+1,t,used+int(!last),true,word|(std::uint64_t(1)<<d));
    }
    void restricted_half() {
        int t=n/2;
        for(bool k: {false,true})
            half(block({162,299,23},k,1),1,t,1,k,k);
        std::cout<<"width "<<n<<" first "<<t<<" sites in at most "<<limit
                 <<" runs, prefixes "<<prefixes<<", modular survivors "<<attempted
                 <<", exact hits "<<solutions<<"\n";
    }
    void run() {
        State seed{162,299,23};
        if(block(seed,true,n).h==target) ++hits[1];
        suffix(seed,n,0);
        // Nonempty prefixes may start in either letter. The sole K^n and
        // the bare P^b K^a are already handled separately above.
        for(bool k: {false,true}) {
            for(int l=1;l<=n-2;++l) {
                path.assign(l,k?'K':'P');
                visit(block(seed,k,l),n-l,1,k);
            }
        }
        std::cout<<"width "<<n<<" (prefixes, hits) by run count\n";
        for(int r=1;r<=limit;++r) std::cout<<r<<" "<<classes[r]<<" "<<hits[r]<<"\n";
    }
};
int main(int argc,char**argv){
    int r=argc>1?std::stoi(argv[1]):7;
    if(r<2 || r>15) return 2;
    bool half=argc>2 && std::string(argv[2])=="half";
    I e=(I(1)<<60)*((I(1)<<61)-1);
    if(argc>2 && std::string(argv[2])=="check") {
        for(int n=4;n<=8;++n) {
            for(int x=(1<<(n-1));x<(1<<n);++x) {
                State state{162,299,23};
                for(int y=x;y;y>>=1) state=Search::block(state,y&1,1);
                Search solver{state.h,n,n};
                for(bool k: {false,true}) solver.half(Search::block({162,299,23},k,1),1,n/2,1,k,k);
                if(!solver.solutions) return 3;
            }
        }
        std::cout<<"small prefix inverses passed\n"; return 0;
    }
    for(int n:{113,114}) { Search solver{e,n,r}; if(half) solver.restricted_half(); else solver.run(); }
}
