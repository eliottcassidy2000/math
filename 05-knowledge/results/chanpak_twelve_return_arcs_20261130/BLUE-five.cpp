// Minimum height on a mark and five matched return arcs. Seed with order nine.
#define main inherited_group_census_main
#include "../chanpak_63_group_actions_20261129/group_extensions.cpp"
#undef main
#include <climits>

bool matches(int rows, int cols, const Rows& a) {
    if (!rows) return true;
    int i=pos(rows);
    for (int x=a[i]&cols; x; x&=x-1)
        if (matches(rows ^ (1<<i),cols ^ (x & -x),a)) return true;
    return false;
}

bool full_match(const Rows& a, int n) {
    int all=(1<<n)-1;
    for (int v=0; v<n; ++v)
        if (hamming(a[v])==n/2 && matches(a[v],all ^ (1<<v) ^ a[v],a)) return true;
    return false;
}

Rows extend(Rows a, int n, int mask) {
    a[n]=mask;
    for (int i=0; i<n; ++i) if (!(mask & (1<<i))) a[i] |= 1<<n;
    return a;
}

int main() {
    const int cap=625;
    Keys parents, minimizers;
    int seeds=0;
    std::string word;
    Profile p;
    while(std::cin >> word) {
        if (word.size()!=36) return 1;
        int k=0;
        Rows a{};
        for (int i=0;i<9;++i) for (int j=i+1;j<9;++j)
            if (word[k++]=='1') a[i]|=1<<j; else a[j]|=1<<i;
        if (!full_match(a,9)) continue;
        p.calculate(a,9);
        if (p.h>cap) continue;
        ++seeds;
        for (int b=0;b<512;++b) if (p.heights[b]<=cap)
            parents.insert(encode(canonical(extend(a,9,b),10),10));
    }
    int best=cap+1;
    for (const auto& key:parents) {
        Rows a=decode(key,10);
        p.calculate(a,10);
        for (int b=0; b<1024; ++b) {
            int h=p.heights[b];
            if (h>=cap+1 || h>best) continue;
            Rows t=extend(a,10,b);
            if (!full_match(t,11)) continue;
            if (h<best) { best=h; minimizers.clear(); }
            minimizers.insert(encode(canonical(t,11),11));
        }
    }
    if (minimizers.empty()) return 2;
    Rows bestrows=decode(*min_element(minimizers.begin(),minimizers.end()),11);
    std::cout << "order9_matched_seeds " << seeds << " order10_parents " << parents.size()
              << " min11_paths " << best << " minimizer_classes " << minimizers.size() << "\n";
    std::cout << "minimizer_rows";
    for (int i=0;i<11;++i) std::cout << ' ' << bestrows[i];
    std::cout << "\n";
}
