// Screen the first three widths on strongly connected eleven-vertex contractions.
// Reuse the repo's validated endpoint DP, quadratic insertion table, and canonicalizer.
#define main strong_extension_original_main
#include "../chanpak_63_group_actions_20261129/group_extensions.cpp"
#undef main
#include <map>
#include <limits>
#include <tuple>

std::string bitword(const Rows &rows, int n);

Rows extend(Rows rows, int n, unsigned mask) {
    rows[n]=mask;
    for(int i=0;i<n;++i) if(!(mask&(1U<<i))) rows[i]|=1U<<n;
    return rows;
}

int required(int scale, int width, int sign) {
    const int x=scale*(1<<width);
    return 2*x*x-x+sign;
}

void print_profile(const Rows &rows,int mark) {
    std::vector<int> word;
    for(int v=0;v<11;++v) if(v!=mark) word.push_back(v);
    std::array<int,7> coefficients{};
    auto upper=[&](int v){return (rows[v] & (1U<<mark))!=0;};
    do {
        int g=!upper(word.front()) + int(upper(word.back()));
        int compulsory=0;
        bool allowed=true;
        for(int i=1;i<10;++i) {
            const int a=word[i-1], b=word[i];
            const bool gap=upper(a) && !upper(b);
            g+=gap;
            if(!(rows[a] & (1U<<b))) {
                if(!gap) {allowed=false; break;}
                ++compulsory;
            }
        }
        if(!allowed) continue;
        int factor=1;
        for(int j=0;j<=compulsory;++j) {
            coefficients[g-j]+=factor;
            factor=-factor*(compulsory-j)/(j+1);
        }
    } while(std::next_permutation(word.begin(),word.end()));
    std::cout<<" profile";
    for(int value:coefficients) std::cout<<" "<<value;
}

std::pair<int,int> upper_flips(const Rows &upper, int v, int scale) {
    Profile p;
    p.calculate(upper,11);
    if(p.h!=required(scale,1,1) || p.heights[upper[v]]!=required(scale,2,1)) std::abort();
    int first=0,both=0;
    for(int i=0;i<11;++i) for(int j=i+1;j<11;++j) {
        if(i==v || j==v || p.flipped(upper,i,j)!=required(scale,1,-1)) continue;
        ++first;
        Rows lower=flip(upper,i,j);
        Profile q;
        q.calculate(lower,11);
        both+=q.heights[lower[v]]==required(scale,2,-1);
        std::cout<<"upper passing both widths, flip matches lower first: scale "<<scale
                 <<" upper "<<bitword(upper,11)<<" flip "<<i<<","<<j<<" mark "<<v
                 <<" lower second "<<q.heights[lower[v]];
        print_profile(lower,v);
        print_profile(upper,v);
        std::cout<<"\n";
    }
    return {first,both};
}

void screen(const Keys &eleven, int scale, int sign) {
    long marked2=0, marked3=0, pairs1=0, pairs2=0, pairs3=0;
    std::map<int,int> third;
    long upper1=0,upper2=0;
    using Near = std::tuple<int,int,std::string,int,int,int>;
    Near best{std::numeric_limits<int>::max(),0,"",0,0,0};
    for(const auto &code:eleven) {
        Rows rows=decode(code,11);
        Profile p;
        p.calculate(rows,11);
        if(p.h!=required(scale,1,sign)) std::abort();
        for(int v=0;v<11;++v) {
            if(p.heights[rows[v]]!=required(scale,2,sign)) continue;
            ++marked2;
            if(sign==1) {
                auto arcs=upper_flips(rows,v,scale);
                upper1+=arcs.first; upper2+=arcs.second;
            }
            Rows two=extend(rows,11,rows[v]);
            Profile next;
            next.calculate(two,12);
            const int h3=next.heights[two[v]];
            ++third[h3];
            marked3+=(h3==required(scale,3,sign));
        }
        if(sign!= -1) continue;
        for(int i=0;i<11;++i) for(int j=i+1;j<11;++j) {
            if(p.flipped(rows,i,j)!=required(scale,1,1)) continue;
            Rows upper=flip(rows,i,j);
            if(!strong(upper,11)) continue;
            ++pairs1;
            Profile q;
            q.calculate(upper,11);
            for(int v=0;v<11;++v) {
                if(v==i || v==j) continue;
                const int dlo=std::abs(p.heights[rows[v]]-required(scale,2,-1));
                const int dhi=std::abs(q.heights[upper[v]]-required(scale,2,1));
                if(std::max(dlo,dhi)<=std::get<0>(best))
                    best=std::min(best,Near{std::max(dlo,dhi),dlo+dhi,bitword(rows,11),i,j,v});
                if(p.heights[rows[v]]!=required(scale,2,-1) ||
                   q.heights[upper[v]]!=required(scale,2,1)) continue;
                ++pairs2;
                Rows lo2=extend(rows,11,rows[v]), hi2=extend(upper,11,upper[v]);
                Profile lo,hi;
                lo.calculate(lo2,12); hi.calculate(hi2,12);
                pairs3+=(lo.heights[lo2[v]]==required(scale,3,-1) &&
                         hi.heights[hi2[v]]==required(scale,3,1));
            }
        }
    }
    std::cout<<"scale "<<scale<<" sign "<<sign<<" first classes "<<eleven.size()
             <<" width2 marks "<<marked2<<" width3 marks "<<marked3<<"; third counts";
    for(auto [h,c]:third) std::cout<<" "<<h<<":"<<c;
    std::cout<<"\n";
    if(sign==1) std::cout<<"strong upper width2 marks, unrestricted lower arcs "
                         <<upper1<<" first, "<<upper2<<" both\n";
    if(sign==-1) std::cout<<"simultaneous: arcs at width1 "<<pairs1
                          <<", marks at widths1,2 "<<pairs2<<", at widths1,2,3 "<<pairs3<<"\n";
    if(pairs1) {
        auto [radius,total,bits,i,j,v]=best;
        std::cout<<"best simultaneous width2: radius "<<radius<<" total "<<total
                 <<" lower "<<bits<<" flip "<<i<<","<<j<<" mark "<<v;
        Rows lower{};
        int b=0;
        for(int x=0;x<11;++x) for(int y=x+1;y<11;++y)
            if(bits[b++]=='1') lower[x]|=1U<<y; else lower[y]|=1U<<x;
        for(const auto &rows:{lower,flip(lower,i,j)}) {
            Profile p,dbl;
            p.calculate(rows,11);
            Rows two=extend(rows,11,rows[v]);
            dbl.calculate(two,12);
            std::cout<<" ("<<p.h<<","<<p.heights[rows[v]]<<","<<dbl.heights[two[v]]<<")";
        }
        std::cout<<"\n";
    }
}

std::string bitword(const Rows &rows, int n) {
    std::string bits;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j)
        bits += (rows[i] & (1U<<j)) ? '1' : '0';
    return bits;
}

Rows parse(const std::string &bits, int n) {
    if(int(bits.size())!=n*(n-1)/2) std::abort();
    Rows rows{};
    int bit=0;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
        const char digit=bits[bit++];
        if(digit=='1') rows[i]|=1U<<j;
        else if(digit=='0') rows[j]|=1U<<i;
        else std::abort();
    }
    return rows;
}

constexpr int scales[] = {8,16,32,64};

int stream() {
    std::vector<bool> candidate(required(64,1,1)+1);
    for(int scale:scales) for(int sign:{-1,1}) candidate[required(scale,1,sign)]=true;
    std::map<int,Keys> hits;
    std::string bits;
    int parents=0;
    while(std::getline(std::cin,bits)) {
        Rows rows=parse(bits,10);
        Profile p;
        p.calculate(rows,10);
        ++parents;
        for(int scale:scales) if(p.h==required(scale,1,1))
            for(int v=0;v<10;++v) if(p.heights[rows[v]]==required(scale,2,1))
                std::cout<<"M "<<scale<<" "<<bits<<" "<<v<<"\n";
        for(int mask=1;mask<1023;++mask) {
            unsigned h=p.heights[mask];
            if(h<candidate.size() && candidate[h])
                hits[h].insert(encode(canonical(extend(rows,10,mask),11),11));
        }
    }
    std::cout<<"P "<<parents<<"\n";
    for(auto &it:hits) for(const auto &key:it.second)
        std::cout<<it.first<<" "<<bitword(decode(key,11),11)<<"\n";
    return 0;
}

int merge() {
    std::map<int,Keys> hits;
    std::string tag,bits;
    int weak_parents=0,weak_arcs1=0,weak_arcs2=0;
    int parents=0;
    while(std::cin>>tag) {
        if(tag=="P") {
            int count;
            std::cin>>count;
            parents+=count;
        } else if(tag=="M") {
            int scale,v;
            std::cin>>scale>>bits>>v;
            const Rows parent=parse(bits,10);
            ++weak_parents;
            for(unsigned mask:{0U,1023U}) {
                auto arcs=upper_flips(extend(parent,10,mask),v,scale);
                weak_arcs1+=arcs.first; weak_arcs2+=arcs.second;
            }
        } else {
            std::cin>>bits;
            hits[std::stoi(tag)].insert(encode(parse(bits,11),11));
        }
    }
    const int class_counts[]={50,18,444,429,6708,6219,38567,37556};
    int index=0;
    for(int scale:scales) for(int sign:{-1,1})
        if(hits[required(scale,1,sign)].size()!=class_counts[index++]) {
            std::cerr<<"incomplete eleven-vertex class totals\n";
            return 3;
        }
    if(parents!=9355949 || weak_parents!=8) {
        std::cerr<<"incomplete ten-vertex parent stream\n";
        return 3;
    }
    std::cout<<"strong order-ten parents "<<parents<<"\n";
    std::cout<<"weak uppers: padded "<<weak_parents
             <<" order-ten marks, unrestricted lower arcs "<<weak_arcs1
             <<" first, "<<weak_arcs2<<" both\n";
    for(int scale:scales) for(int sign:{-1,1})
        screen(hits[required(scale,1,sign)],scale,sign);
    return 0;
}

int main(int argc,char**argv) {
    if(argc!=2) return 2;
    if(std::string(argv[1])=="--stream") return stream();
    if(std::string(argv[1])=="--merge") return merge();
    return 2;
}
