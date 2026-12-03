// Hamiltonian-height range over all order labellings of the pentagon and Petersen graph.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

using Label = std::array<int, 10>;

int height(const std::vector<int>& preceding) {
    const int n = preceding.size();
    int paths[1 << 10][10] = {};
    for (int i = 0; i < n; ++i) paths[1 << i][i] = 1;
    for (int mask = 1; mask < (1 << n); ++mask)
        for (int ends = mask; ends; ends &= ends - 1) {
            const int end = __builtin_ctz(ends), prev = mask ^ (1 << end);
            for (int choices = prev & preceding[end]; choices; choices &= choices - 1)
                paths[mask][end] += paths[prev][__builtin_ctz(choices)];
        }
    return std::accumulate(paths[(1 << n)-1], paths[(1 << n)-1]+n, 0);
}

int main() {
    for (int n : {5, 10}) {
        std::vector<int> duads;
        for (int a=0; a<5; ++a) for (int b=a+1; b<5; ++b) duads.push_back((1<<a)|(1<<b));
        Label order;
        std::iota(order.begin(), order.end(), 0);
        std::map<int,int> histogram;
        std::map<int,Label> witness;
        int nonstrong = 0;
        do {
            // Same canonical Petersen labellings as the inherited petersen_support.py.
            if (n==10 && (order[0]!=0 || !std::is_sorted(order.begin()+1, order.begin()+4)
                    || order[1]>=*std::min_element(order.begin()+4, order.begin()+7))) continue;
            std::vector<int> pred(n);
            for (int u=0; u<n; ++u) for (int v=u+1;v<n; ++v) {
                bool edge = n==5 ? (v-u==1 || v-u==4) : !(duads[u] & duads[v]);
                int a=std::min(order[u],order[v]), b=std::max(order[u],order[v]);
                if(edge) std::swap(a,b);
                pred[b] |= 1<<a;
            }
            auto reach = pred;
            for (int via = 0; via < n; ++via) for (int v = 0; v < n; ++v)
                if (reach[v] & (1 << via)) reach[v] |= reach[via];
            const int full = (1 << n)-1;
            if (!std::all_of(reach.begin(), reach.end(), [full](int mask){return mask==full;})) ++nonstrong;
            int h=height(pred);
            ++histogram[h];
            witness.emplace(h,order);
        } while(std::next_permutation(order.begin(),order.begin()+n));
        int total=0;
        for(const auto& item:histogram) total+=item.second;
        std::cout<<n<<" sites, "<<total<<" labellings, "<<histogram.size()<<" heights, "<<nonstrong<<" nonstrong. ";
        for(int h:{histogram.begin()->first,histogram.rbegin()->first}) {
            std::cout<<h<<" ("<<histogram.at(h)<<", order-map ";
            for(int i=0;i<n;++i) std::cout<<witness[h][i];
            std::cout<<") ";
        }
        if(n==5) {
            std::cout<<"all ";
            for(const auto& item:histogram)std::cout<<item.first<<' ';
        }
        std::cout<<'\n';
    }
}
