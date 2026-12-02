// The inherited apex polynomial counts every orientation after adjoining a site.
#define main previous_apex_main
#include "../shadow_entropy_prescribed_switch_20261202/one_edit_inverse.cpp"
#undef main

int main(int argc,char** argv) {
    const bool show = argc==2 && std::string(argv[1])=="--witness";
    if (argc!=1 && !show) return 2;
    constexpr int last = 16;
    std::array<int,last+1> radius;
    radius.fill(99);
    std::array<std::string,last+1> witnesses;
    auto observe = [&](Count h, int edits, const std::vector<int>& sizes, unsigned parent, unsigned child) {
        if (h % 7 || h < 35) return;
        Count power = h/7 - 1;
        if ((power & (power-1)) || power>(1u<<last)) return;
        int k = __builtin_ctzll(power);
        if (edits>=radius[k]) return;
        radius[k]=edits;
        std::ostringstream witness;
        witness << " blocks";
        for (auto s:sizes) witness << " " << s;
        witness << " parent " << parent << " final " << child;
        witnesses[k]=witness.str();
    };
    int types = 0;
    auto examine = [&](const std::vector<int>& sizes) {
        auto out = expand(sizes);
        Apex apex(out);
        observe(std::accumulate(apex.start.begin(),apex.start.end(),Count(0)),0,sizes,0,0);
        auto parents=circular_extensions(out);
        unsigned n=out.size(), limit=1u<<n;
        std::vector<std::int64_t> values(limit), linear(n);
        values[0]=apex.height(0);
        for (unsigned i=0;i<n;++i) linear[i]=static_cast<std::int64_t>(apex.height(1u<<i))-values[0];
        for (unsigned q=1;q<limit;++q) {
            unsigned old=q&(q-1), i=__builtin_ctz(q);
            auto h=values[old]+linear[i];
            for (unsigned r=old;r;r&=r-1) {
                unsigned j=__builtin_ctz(r);
                h-=static_cast<std::int64_t>(apex.between[i][j]+apex.between[j][i]);
            }
            values[q]=h;
            if (h<35 || h%7 || h>7*((1u<<last)+1)) continue;
            auto v=h/7-1;
            if (v&(v-1)) continue;
            for (auto parent:parents) observe(h,__builtin_popcount(parent^q),sizes,parent,q);
        }
    };
    for (std::string line; std::getline(std::cin,line); ) {
        std::istringstream in(line);
        std::vector<int> sizes;
        for (int x; in>>x; ) sizes.push_back(x);
        if (sizes.size()<3 || sizes.size()%2==0 ||
            *std::min_element(sizes.begin(),sizes.end())<1 ||
            std::accumulate(sizes.begin(),sizes.end(),0)>20) return 2;
        examine(sizes);
        ++types;
    }
    if (types!=526) return 2;
    for (int n=2; n<=20; ++n) examine({n});
    for (int k=2;k<=last;++k) std::cout<<k<<" "<<(radius[k]==99 ? "none" : std::to_string(radius[k]))<<(show ? witnesses[k] : "")<<"\n";
}
