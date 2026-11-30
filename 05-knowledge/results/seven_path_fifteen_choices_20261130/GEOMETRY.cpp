// Enumerate the path-fixed cube from the repository's ordinary class catalogue.
// c++ -std=c++17 -O3 GEOMETRY.cpp -o /tmp/seven-routes
// /tmp/seven-routes 7 < ../../../session212/cycle-levels/classes7.rows
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

struct Catalog {
    int n, free_count;
    std::vector<int> label, height, row;
    std::vector<std::pair<int,int>> gaps;
    explicit Catalog(int order): n(order), free_count((n-1)*(n-2)/2),
                                label(1<<free_count,-1), row(n) {
        for (int i=0; i<n; ++i)
            for (int j=i+2; j<n; ++j) gaps.emplace_back(i,j);
    }
    void register_paths(int unused, std::vector<int>& order, int id) {
        if (unused==0) {
            int code=0;
            for (int b=0; b<free_count; ++b) {
                auto [i,j]=gaps[b];
                if ((row[order[j]]>>order[i])&1) code|=1<<b;
            }
            assert(label[code]==-1 || label[code]==id);
            label[code]=id;
            ++height[id];
            return;
        }
        int next=unused;
        if (!order.empty()) next &= row[order.back()];
        for (; next; next&=next-1) {
            int v=__builtin_ctz(next);
            order.push_back(v);
            register_paths(unused^(1<<v),order,id);
            order.pop_back();
        }
    }
    void read() {
        while (std::cin >> row[0]) {
            for (int i=1; i<n; ++i) std::cin>>row[i];
            int id=height.size();
            height.push_back(0);
            std::vector<int> order;
            register_paths((1<<n)-1,order,id);
        }
        assert(std::find(label.begin(),label.end(),-1)==label.end());
    }
};

struct Sets {
    std::vector<int> parent;
    explicit Sets(int count): parent(count,-1) {}
    int root(int i) {
        if (parent[i]<0) return i;
        return parent[i]=root(parent[i]);
    }
    void join(int i, int j) {
        i=root(i); j=root(j);
        if (i==j) return;
        if (parent[i]>parent[j]) std::swap(i,j);
        parent[i]+=parent[j];parent[j]=i;
    }
};

// Shortest route with neutral preparation, starting anywhere at bottom height.
void show_route(const Catalog& c, int low, int high) {
    std::vector<int> prev(c.label.size(), -1);
    std::queue<int> pending;
    for (int i=0; i<int(prev.size()); ++i) {
        if (c.height[c.label[i]]!=low) continue;
        prev[i]=i;
        pending.push(i);
    }
    while (!pending.empty()) {
        int i=pending.front();
        pending.pop();
        int h=c.height[c.label[i]];
        if (h==high) {
            std::vector<int> route{i};
            while (prev[i]!=i) {
                i=prev[i];
                route.push_back(i);
            }
            std::reverse(route.begin(), route.end());
            std::cout<<"neutral itinerary";
            for (int j:route) std::cout<<" "<<c.height[c.label[j]]<<"@"<<j;
            std::cout<<"\n";
            return;
        }
        for (int bit=0; bit<c.free_count; ++bit) {
            int j=i^(1<<bit);
            int next=c.height[c.label[j]];
            if (prev[j]!=-1 || next>high || (next!=h && next!=h+2)) continue;
            prev[j]=i;
            pending.push(j);
        }
    }
}

// Count strict routes from strong bottoms. A backward chord across each
// initial path cut is equivalent to strong connectivity.
void count_strong_routes(const Catalog& c, int low,
                         const std::vector<std::vector<int>>& layers) {
    if (low>=int(layers.size())) return;
    std::vector<std::uint64_t> counts(c.label.size());
    for (int i:layers[low]) {
        int cuts=0;
        for (int bits=i; bits; bits&=bits-1) {
            auto [a,b]=c.gaps[__builtin_ctz(bits)];
            cuts |= (1<<b)-(1<<a);
        }
        if (cuts==(1<<(c.n-1))-1) counts[i]=1;
    }
    for (int h=low; h+2<int(layers.size()); h+=2) {
        std::uint64_t total=0;
        for (int i:layers[h]) if (counts[i]) {
            for (int bit=0; bit<c.free_count; ++bit) {
                int j=i^(1<<bit);
                if (c.height[c.label[j]]!=h+2) continue;
                counts[j]+=counts[i];
                total+=counts[i];
            }
        }
        if (!total) break;
        std::cout<<"route-count "<<c.n<<" "<<low<<" "<<(h-low)/2+1<<" "<<total<<"\n";
    }
}

int main(int argc, char** argv) {
    if (argc!=2) return 1;
    const int n=std::atoi(argv[1]);
    if (n<3 || n>8) return 1;
    Catalog c(n);
    c.read();
    const int N=c.label.size(),k=c.free_count;
    Sets tile_neutral(N), class_neutral(c.height.size());
    std::vector<std::vector<int>> by_height(*std::max_element(c.height.begin(),c.height.end())+1);
    for (int i=0; i<N; ++i) by_height[c.height[c.label[i]]].push_back(i);
    for (int i=0;i<N;++i) {
        int a=c.label[i];
        for (int bits=i; bits; bits&=bits-1) {
            int j=i^(bits&-bits);
            if (c.height[a]!=c.height[c.label[j]]) continue;
            tile_neutral.join(i,j);
            class_neutral.join(a,c.label[j]);
        }
    }
    std::vector<int> terrace_tile(N), terrace_class(c.height.size());
    std::vector<int> far_tile(N), step(N,-1);
    std::vector<int> far_class(c.height);
    for (int h=int(by_height.size())-1; h>=1; h-=2) {
        for (int i:by_height[h]) {
            int a=c.label[i]; far_tile[i]=h;
            int t=tile_neutral.root(i), q=class_neutral.root(a);
            terrace_tile[t]=std::max(terrace_tile[t],h);
            terrace_class[q]=std::max(terrace_class[q],h);
            for (int bit=0; bit<k; ++bit) {
                int other=i^(1<<bit), b=c.label[other];
                if (c.height[b]!=h+2) continue;
                terrace_tile[t]=std::max(terrace_tile[t],terrace_tile[tile_neutral.root(other)]);
                terrace_class[q]=std::max(terrace_class[q],terrace_class[class_neutral.root(b)]);
                far_class[a]=std::max(far_class[a],far_class[b]);
                if (far_tile[other]>far_tile[i]) {
                    far_tile[i]=far_tile[other]; step[i]=bit;
                }
            }
        }
    }
    std::cout<<"order "<<n<<" bottom classes "<<c.height.size()<<" tilings "<<N<<"\n";
    int maximum=0, maxclass=0;
    for (int h=1; h<int(by_height.size()); h+=2) {
        if (by_height[h].empty()) continue;
        int fp=h,cl=h,ft=h,ct=h,bot=by_height[h].front();
        for (int i:by_height[h]) {
            ft=std::max(ft,terrace_tile[tile_neutral.root(i)]);
            ct=std::max(ct,terrace_class[class_neutral.root(c.label[i])]);
            cl=std::max(cl,far_class[c.label[i]]);
            if (far_tile[i]>fp) { fp=far_tile[i];bot=i; }
        }
        maximum=std::max(maximum,(fp-h)/2);maxclass=std::max(maxclass,(cl-h)/2);
        if (h<=73 || fp!=cl || ft!=ct)
            std::cout << h<<" "<<fp<<" "<<cl<<" "<<ft<<" "<<ct<<" mask "<<bot<<" bits";
        if (h<=73 || fp!=cl || ft!=ct) {
            int i=bot;
            while (step[i]>=0) {int bit=step[i];std::cout<<" "<<bit; i^=1<<bit;}
            std::cout<<"\n";
        }
    }
    if (n==5) {
        std::map<int,std::map<int,int>> histogram;
        for (int i:by_height[9]) {
            int exits=0;
            for (int b=0; b<k; ++b)
                exits+=c.height[c.label[i^(1<<b)]]==11;
            ++histogram[c.label[i]][exits];
        }
        for (const auto& [id, degrees]:histogram) {
            std::cout<<"nine-class "<<id;
            for (auto [exits, viewpoints]:degrees)
                std::cout<<" "<<exits<<" exits at "<<viewpoints<<" viewpoints";
            std::cout<<"\n";
        }
    }
    if (n>=7) {
        show_route(c,25,31);
        show_route(c,67,77);
    }
    for (int h : {9,23,25,55}) count_strong_routes(c,h,by_height);
    for (int target : {45,47,49,51,53,57,59}) {
        bool found=false;
        if (by_height.size()<=55) break;
        for (int i:by_height[55]) {
            for (int bit=0; bit<k; ++bit) {
                int j=i^(1<<bit);
                if (c.height[c.label[j]]!=target) continue;
                std::cout << "ordinary edge "<<55<<"@"<<i<<" "<<target<<"@"<<j<<"\n";
                found=true;
                break;
            }
            if (found) break;
        }
    }
    std::cout<<"longest fixed/class "<<maximum<<" "<<maxclass<<"\n";
}
