// Enumerate strong tournament extensions up to the indicated height bound.
// Build with nauty's include and library directories (see GROUPS.md).
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
#include <nauty/nauty.h>
#include <nauty/nautinv.h>

constexpr int limit = 12;
using Rows = std::array<unsigned short, limit>;
using Keys = std::unordered_set<std::string>;

int pos(int mask) { return __builtin_ctz(unsigned(mask)); }
int hamming(int mask) { return __builtin_popcount(unsigned(mask)); }

bool strong(const Rows& rows, int n) {
    // In a tournament, all proper ascending Landau inequalities are strict iff strong.
    std::array<int,limit> scores{};
    for (int i=0; i<n; ++i) scores[i]=hamming(rows[i]);
    std::sort(scores.begin(),scores.begin()+n);
    int sum=0;
    for (int k=1; k<n; ++k) {
        sum+=scores[k-1];
        if (sum==k*(k-1)/2) return false;
    }
    return true;
}

Rows canonical(const Rows& rows, int n) {
    graph input[limit]{}, output[limit]{};
    int lab[limit], ptn[limit], orbits[limit];
    for(int i=0;i<n;++i)
        for(int m=rows[i];m;m&=m-1) ADDONEARC(input,i,pos(m),1);
    static DEFAULTOPTIONS_DIGRAPH(options);
    options.getcanon=TRUE;
    statsblk stats;
    densenauty(input,lab,ptn,orbits,&options,&stats,1,n,output);
    Rows answer{};
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        if(ISELEMENT(GRAPHROW(output,i,1),j)) answer[i]|=1<<j;
    return answer;
}

Rows flip(Rows a,int i,int j) {a[i]^=1<<j;a[j]^=1<<i;return a;}

struct Profile {
    int heights[1<<limit], w[limit][limit], h;
    void calculate(const Rows& rows, int n) {
        const int full=(1<<n)-1;
        static int end[1<<limit][limit], start[1<<limit][limit];
        for (auto& row : w) std::fill(row, row + limit, 0);
        for(int m=1;m<=full;++m) for(int v=m;v;v&=v-1) {
            int i=pos(v), rest=m^(1<<i), left=rest==0, right=rest==0;
            for(int t=rest&~rows[i];t;t&=t-1)left+=end[rest][pos(t)];
            for(int t=rest&rows[i];t;t&=t-1)right+=start[rest][pos(t)];
            end[m][i]=left; start[m][i]=right;
        }
        h=0;
        for(int i=0;i<n;++i)h+=end[full][i];
        for(int m=1;m<full;++m){
            int other=full^m;
            for(int v=m;v;v&=v-1) {
                int i=pos(v), number=end[m][i]; if(!number)continue;
                for(int t=other;t;t&=t-1){int j=pos(t);w[i][j]+=number*start[other][j];}
            }
        }
        int linear[limit]{};
        for(int i=0;i<n;++i){
            linear[i]=start[full][i]-end[full][i];
            for(int j=0;j<n;++j)linear[i]+=w[j][i];
        }
        heights[0]=h;
        for(int m=1;m<=full;++m){
            int i=pos(m),rest=m&(m-1), value=heights[rest]+linear[i];
            for(int t=rest;t;t&=t-1){int j=pos(t);value-=w[i][j]+w[j][i];}
            heights[m]=value;
        }
    }

    int flipped(const Rows& rows,int i,int j) const {
        return h+((rows[i]&(1<<j)) ? w[j][i]-w[i][j] : w[i][j]-w[j][i]);
    }
};

std::string encode(const Rows& a,int n) {
    std::string s;
    for(int i=0;i<n;++i){s+=char(a[i]&255);s+=char(a[i]>>8);}
    return s;
}
Rows decode(const std::string& s,int n) {
    Rows a{};
    for(int i=0;i<n;++i)a[i]=static_cast<unsigned char>(s[2*i])+(static_cast<unsigned char>(s[2*i+1])<<8);
    return a;
}

struct Census {
    int center, gain, bound, last_order;
    void run() const {
        Keys parents;
        std::string line;
        while(std::getline(std::cin,line)){
            if(line.size()<42 || line[36]!=' ') continue;
            if(std::atoi(line.c_str()+39)>bound)continue;
            Rows a{}; int bit=0;
            for(int i=0;i<9;++i)for(int j=i+1;j<9;++j)
                if(line[bit++]=='1')a[i]|=1<<j;else a[j]|=1<<i;
            if(strong(a,9))parents.insert(encode(a,9));
        }
        for(int n=9;n<=last_order;++n){
            Keys children, nonstrong_centers;
            long states=0, left=0,right=0,both=0,squares=0,upper=0;
            Profile p;
            for(const auto& key:parents){
                Rows a=decode(key,n); p.calculate(a,n);
                if(p.h>bound)std::abort();
                upper+=p.h==center+gain;
                if(p.h==center+gain){
                    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
                        if(p.flipped(a,i,j)!=center)continue;
                        Rows middle=flip(a,i,j);
                        if(!strong(middle,n))
                            nonstrong_centers.insert(encode(canonical(middle,n),n));
                    }
                }
                if(p.h==center){
                    ++states;
                    std::vector<std::pair<int,int>> minus,plus;
                    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
                        int v=p.flipped(a,i,j);
                        if(v==center-gain)minus.emplace_back(i,j);
                        if(v==center+gain)plus.emplace_back(i,j);
                    }
                    left+=!minus.empty();right+=!plus.empty();
                    if(!minus.empty() && !plus.empty()){
                        ++both; bool square=false;
                        for(auto [i,j]:minus){
                            Rows shifted=flip(a,i,j); Profile q; q.calculate(shifted,n);
                            if(q.h!=center-gain)std::abort();
                            for(auto [v,w]:plus)square|=(q.flipped(shifted,v,w)==center);
                        }
                        squares+=square;
                        if(both==1 || (square&&squares==1)){
                            std::cout<<"witness "<<n<<" rows";for(int i=0;i<n;++i)std::cout<<" "<<a[i];
                            std::cout<<" lower "<<minus[0].first<<" "<<minus[0].second
                                     <<" upper "<<plus[0].first<<" "<<plus[0].second<<" square "<<square<<std::endl;
                        }
                    }
                }
                if(n==last_order)continue;
                for(int mask=1;mask<(1<<n)-1;++mask)if(p.heights[mask]<=bound){
                    Rows child=a;child[n]=mask;
                    for(int i=0;i<n;++i)if(!(mask&(1<<i)))child[i]|=1<<n;
                    children.insert(encode(canonical(child,n+1),n+1));
                }
            }
            long nonstrong_both=0;
            for(const auto& key:nonstrong_centers){
                Rows middle=decode(key,n);
                p.calculate(middle,n);
                if(p.h!=center)std::abort();
                bool has_down=false;
                for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
                    has_down|=(p.flipped(middle,i,j)==center-gain);
                if(has_down) {
                    ++nonstrong_both;
                    if(nonstrong_both==1){
                        std::cout<<"nonstrong witness "<<n<<" rows";
                        for(int i=0;i<n;++i)std::cout<<" "<<middle[i];
                        std::cout<<std::endl;
                    }
                }
            }
            std::cout<<"order "<<n<<" total "<<parents.size()<<" center "<<states
                     <<" down "<<left<<" up "<<right<<" both "<<both<<" squares "<<squares
                     <<" upper "<<upper<<" adjacent nonstrong "<<nonstrong_centers.size()
                     <<" also down "<<nonstrong_both<<std::endl;
            parents=std::move(children);
        }
    }
};

int main(int argc,char**argv){
    if(argc!=5) return 2;
    Census search{std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3]),std::atoi(argv[4])};
    if(search.last_order<9||search.last_order>limit||search.center>search.bound)return 2;
    search.run();
}
