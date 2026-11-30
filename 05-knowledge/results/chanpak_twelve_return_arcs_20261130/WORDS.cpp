// For each colored word and set of defective U-to-L transitions, maximize the
// number of labeled vertex orders on every marked coloring of each small class.
#include <algorithm>
#include <bit>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
int main(int argc,char** argv) {
    if (argc!=2) return 1;
    const int n=std::stoi(argv[1]);
    if (n<2 || n>7) return 1;
    const int color_count=1<<n, stride=1<<(n-1);
    const int total=color_count*stride;
    std::vector<int> best(total), all(color_count);
    std::string line;
    while (std::cin>>line) {
        if (int(line.size())!=n*(n-1)/2) return 1;
        int adj[7][7]{}, at=0;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            if (line[at]!='0' && line[at]!='1') return 1;
            adj[i][j]=line[at++]=='1'; adj[j][i]=1-adj[i][j];
        }
        std::vector<int> counts(color_count*total), sums(color_count*color_count);
        std::vector<int> order(n);
        std::iota(order.begin(),order.end(),0);
        do {
            int wrong=0;
            for (int i=0;i+1<n;++i) wrong |= (1-adj[order[i]][order[i+1]])<<i;
            // Consecutive bad edges cannot both be U-to-L.
            if (wrong & (wrong<<1)) continue;
            int constrained=wrong|(wrong<<1);
            int free_bits=(color_count-1)^constrained;
            for (int free=free_bits;;free=(free-1)&free_bits) {
                int colors=free|wrong, coloring=0;
                for (int bits=colors;bits;bits&=bits-1)
                    coloring |= 1<<order[std::countr_zero(unsigned(bits))];
                ++counts[coloring*total+colors*stride+wrong];
                ++sums[coloring*color_count+colors];
                if (!free) break;
            }
        } while (std::next_permutation(order.begin(),order.end()));
        for (int c=0;c<color_count;++c) for (int word=0;word<color_count;++word) {
            if (std::popcount(unsigned(c))!=std::popcount(unsigned(word))) continue;
            all[word]=std::max(all[word],sums[c*color_count+word]);
            int eligible=word & ~(word>>1) & (stride-1);
            for (int w=eligible;;w=(w-1)&eligible) {
                int key=word*stride+w;
                best[key]=std::max(best[key],counts[c*total+key]);
                if (!w) break;
            }
        }
    }
    for (int word=0;word<color_count;++word) {
        std::cout<<n<<' '<<word<<" -1 "<<all[word]<<'\n';
        int eligible=word & ~(word>>1) & (stride-1);
        for (int w=eligible;;w=(w-1)&eligible) {
            std::cout<<n<<' '<<word<<' '<<w<<' '<<best[word*stride+w]<<'\n';
            if (!w) break;
        }
    }
}
