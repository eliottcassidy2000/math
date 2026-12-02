// Enumerate raw circular shapes using actual clock samples, then every matching.
#define main previous_window_main
#include "../shadow_entropy_prescribed_switch_20261202/window_check.cpp"
#undef main

int query(Count target, bool triples=false) {
    std::vector<unsigned> parent;
    for (unsigned r;std::cin>>r;) parent.push_back(r);
    int n=parent.size();
    if (n<6 || n>(triples ? 13 : 18) || target<1) return 2;
    unsigned full=(1u<<n)-1;
    std::vector<std::pair<int,int>> pairs;
    for (int i=0;i<n;++i) {
        if ((parent[i]&~full) || (parent[i]>>i&1)) return 2;
        for (int j=i+1;j<n;++j) {
            if (((parent[i] >> j) & 1u) == ((parent[j] >> i) & 1u)) return 2;
            pairs.emplace_back(i,j);
        }
    }
    EndpointDP before(parent);
    auto original=before.contacts();
    int hits=0;
    for (size_t a=0;a<pairs.size();++a) {
        auto [i,j]=pairs[a];
        auto child=parent;
        child[i]^=1u<<j; child[j]^=1u<<i;
        EndpointDP dp(child);
        auto use=dp.contacts();
        for (size_t b=a+1;b<pairs.size();++b) {
            auto [v,w]=pairs[b];
            int start=child[v]>>w&1?v:w, end=(start==v?w:v);
            auto h=dp.height-use[start*n+end]+use[end*n+start];
            if (triples) {
                auto two=child;
                two[v]^=1u<<w; two[w]^=1u<<v;
                EndpointDP after_two(two);
                auto contacts=after_two.contacts();
                for (size_t c=b+1;c<pairs.size();++c) {
                    auto [u,z]=pairs[c];
                    if (!(two[u]>>z&1)) std::swap(u,z);
                    if (h-contacts[u*n+z]+contacts[z*n+u]!=target) continue;
                    auto three=two;
                    three[u]^=1u<<z; three[z]^=1u<<u;
                    require(EndpointDP(three).height==target,"three-edit prediction");
                    std::cout<<i<<","<<j<<" and "<<v<<","<<w<<" and "<<u<<","<<z
                             <<" : "<<before.height<<" "<<dp.height<<" "<<h<<" "<<target<<"\n";
                    ++hits;
                }
                continue;
            }
            if (h!=target) continue;
            auto other=before.height-original[start*n+end]+original[end*n+start];
            auto final=child;
            final[v]^=1u<<w; final[w]^=1u<<v;
            require(EndpointDP(final).height==h,"two-edit prediction");
            std::cout<<i<<","<<j<<" and "<<v<<","<<w<<" : "<<before.height<<" "
                     <<dp.height<<" "<<other<<" "<<h<<" mixed "
                     <<h-dp.height-other+before.height<<"\n";
            ++hits;
        }
    }
    size_t addresses=pairs.size()*(pairs.size()-1)/2;
    if (triples) addresses=addresses*(pairs.size()-2)/3;
    std::cout<<hits<<" successful "<<(triples ? "triples" : "pairs")<<" among "<<addresses<<"\n";
    return 0;
}

int main(int argc,char** argv) {
    if (argc==3 && (std::string(argv[1])=="--predict" || std::string(argv[1])=="--predict-three")) {
        int k=std::stoi(argv[2]);
        if (k<1 || k>31) return 2;
        return query(7*((Count(1)<<k)+1), std::string(argv[1])=="--predict-three");
    }
    if (argc==3 && std::string(argv[1])=="--target") return query(std::stoll(argv[2]));
    int first = argc>1 ? std::atoi(argv[1]) : 5;
    int last = argc>2 ? std::atoi(argv[2]) : 13;
    int top = argc>3 ? std::atoi(argv[3]) : 19;
    if (first<4 || last>18 || first>last || top<2 || top>25) return 2;
    Count ceiling=7*((Count(1)<<top)+1);
    for (int n=first;n<=last;++n) {
        std::map<int,int> phases;
        for (int d=1;d<=q/2;++d) phases.emplace(bracelet(n,markings(points(n,d))),d);
        int shapes=0;
        for (int s=0;s<(1<<n);++s) if (__builtin_popcount(unsigned(s))%2 && bracelet(n,s)==s) ++shapes;
        require(int(phases.size())==shapes,"clock coverage");
        struct Witness {
            int phase, first_start, first_end, second_start, second_end;
            Count via, original;
        };
        std::map<int,Witness> witnesses;
        std::vector<std::pair<int,int>> pairs;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) pairs.emplace_back(i,j);
        for (auto [shape,d]:phases) {
            auto parent=rows(points(n,d));
            EndpointDP original(parent);
            auto subset_height = [&](const EndpointDP& dp,int mask) {
                auto start=dp.end.begin()+mask*n;
                return std::accumulate(start,start+n,Count(0));
            };
            std::vector<unsigned> admissible(n);
            for (int i=0;i<n;++i) for (int j=i+1;j<n;++j)
                if (subset_height(original,original.full^(1<<i)^(1<<j))<=ceiling) {
                    admissible[i]|=1u<<j; admissible[j]|=1u<<i;
                }
            for (size_t a=0;a<pairs.size();++a) {
                auto [i,j]=pairs[a];
                unsigned eligible=admissible[i]&admissible[j];
                if (__builtin_popcount(eligible)<2) continue;
                auto child=parent;
                child[i]^=1u<<j; child[j]^=1u<<i;
                EndpointDP dp(child);
                for (int v=0;v<n;++v) if (subset_height(dp,dp.full^(1<<v))>ceiling)
                    eligible&=~(1u<<v);
                if (__builtin_popcount(eligible)<2) continue;
                auto use=dp.contacts();
                for (size_t b=a+1;b<pairs.size();++b) {
                    auto [v,w]=pairs[b];
                    if (!(eligible>>v&1) || !(eligible>>w&1)) continue;
                    if (!(child[v]>>w&1)) std::swap(v,w);
                    Count h=dp.height-use[v*n+w]+use[w*n+v];
                    if (h%7 || h<35 || h>ceiling) continue;
                    Count power=h/7-1;
                    if (power & (power-1)) continue;
                    int k=__builtin_ctzll(power);
                    if (!witnesses.count(k)) {
                        auto final=child;
                        final[v]^=1u<<w;final[w]^=1u<<v;
                        require(EndpointDP(final).height==h,"direct height check");
                        witnesses[k]={d,i,j,v,w,dp.height,original.height};
                    }
                }
            }
        }
        for (auto [k,w]:witnesses) {
            std::cout<<"k "<<k<<" n "<<n<<" d "<<w.phase<<" pairs "<<w.first_start<<" "<<w.first_end
                     <<" "<<w.second_start<<" "<<w.second_end<<" via "<<w.via<<" from "<<w.original<<"\n";
        }
        std::cout<<"orders through "<<n<<std::endl;
    }
}
