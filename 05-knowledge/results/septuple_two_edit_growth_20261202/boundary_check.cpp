// Search all circular parents at the orders left by double-endpoint deletion.
#define main inherited_one_edit_main
#include "../shadow_entropy_prescribed_switch_20261202/one_edit_inverse.cpp"
#undef main

#include <unordered_set>
using Board = std::vector<Mask>;
using Flags = std::vector<unsigned char>;
using Marked = std::unordered_set<std::uint64_t>;

static unsigned binomial[26][26];

void check(bool value, const char* why) {
    if (!value) throw std::logic_error(why);
}

int lowest(Mask s) { return __builtin_ctz(s); }
int size_of(Mask s) { return __builtin_popcount(s); }

Mask full_mask(int n) { return (1u << n)-1; }

Mask signs_of(int n, Mask word) {
    Mask signs = 0;
    for (int i=1; i<n; ++i)
        signs |= (((signs ^ word) >> (i-1)) & 1u) << i;
    return signs;
}

Mask word_of(int n, Mask signs) {
    return (signs ^ (signs >> 1) ^ ((1u ^ (signs & 1)) << (n-1))) & full_mask(n);
}

Board circular_board(int n, Mask word) {
    Board out(n);
    Mask signs = signs_of(n,word);
    for (int i=0; i<n; ++i) {
        Mask greater = full_mask(n)^full_mask(i+1);
        Mask opposite = ((signs >> i) & 1u) ? full_mask(n)^signs : signs;
        out[i] = greater ^ opposite;
    }
    return out;
}

void flip(Board& out, int i, int j) {
    out[i] ^= 1u << j;
    out[j] ^= 1u << i;
}

Mask rotate_word(int n, Mask word, int step) {
    return ((word << step) | (word >> (n-step))) & full_mask(n);
}

Mask reflect_word(int n, Mask word) {
    Mask other = 0;
    for (int i=0; i<n; ++i) other |= ((word >> i) & 1u) << (n-1-i);
    return other;
}

void mark_orbit(int n, Mask word, Flags& flags, int value) {
    Mask mirror = reflect_word(n,word);
    for (int r=0; r<n; ++r) {
        flags[rotate_word(n,word,r)] = value;
        flags[rotate_word(n,mirror,r)] = value;
    }
}

Mask erase_site(int n, Mask word, int i) {
    // Two neighboring edge marks merge by XOR, keeping the vertex labels ordered.
    int prev = (i+n-1)%n;
    Mask join = ((word >> i) ^ (word >> prev)) & 1u;
    if (i == 0) return ((word >> 1) & full_mask(n-2)) | (join << (n-2));
    return (word & full_mask(prev)) | (join << prev) | ((word >> (i+1)) << i);
}

unsigned capped_height(const Board& out, unsigned cap) {
    int n = out.size();
    std::vector<int> parent(n);
    std::iota(parent.begin(),parent.end(),0);
    auto root = [&](int i) {
        while (parent[i] != i) i = parent[i];
        return i;
    };
    for (int i=0; i<n; ++i) for (int j=0; j<i; ++j) {
        Mask outside = full_mask(n) ^ ((1u << i) | (1u << j));
        if (!((out[i]^out[j]) & outside)) parent[root(i)] = root(j);
    }
    std::vector<int> representative, copies;
    for (int i=0; i<n; ++i) if (root(i) == i) {
        representative.push_back(i);
        int length = 0;
        for (int j=0; j<n; ++j) length += root(j) == i;
        copies.push_back(length);
    }
    int k = copies.size(), states = 1;
    std::vector<int> stride(k);
    std::vector<Mask> pred(k);
    for (int i=0; i<k; ++i) {
        stride[i] = states;
        states *= copies[i]+1;
        for (int j=0; j<k; ++j)
            if ((out[representative[j]] >> representative[i]) & 1u)
                pred[i] |= 1u << j;
    }
    // incoming[state,i] sums the path counts ending in any predecessor of i.
    std::vector<unsigned> incoming(states*k), ending(k);
    for (int state=1; state<states; ++state) {
        for (int i=0; i<k; ++i) {
            int count = state / stride[i] % (copies[i]+1);
            Count ways = 0;
            for (int run=1; run<=count && ways<cap; ++run) {
                int previous = state-run*stride[i];
                ways += Count(binomial[count][run]) *
                        (previous ? incoming[previous*k+i] : 1);
            }
            ending[i] = std::min<Count>(ways,cap);
        }
        if (state+1 == states)
            return std::min<Count>(cap,std::accumulate(ending.begin(),ending.end(),Count(0)));
        for (int i=0; i<k; ++i) {
            Count sum = 0;
            for (Mask s=pred[i]; s; s &= s-1) sum += ending[lowest(s)];
            incoming[state*k+i] = std::min<Count>(sum,cap);
        }
    }
    return 1;
}

struct LowCircular {
    Flags flag;
    std::vector<Mask> representative;
};

LowCircular next_level(int n, const Flags& previous, unsigned cap) {
    LowCircular next{Flags(1u << n), {}};
    Flags seen(1u << n);
    for (Mask w=1; w<seen.size(); ++w) {
        if (!(size_of(w)&1) || seen[w]) continue;
        mark_orbit(n,w,seen,1);
        bool eligible = true;
        for (int i=0; i<n && eligible; ++i) eligible = previous[erase_site(n,w,i)];
        if (eligible && capped_height(circular_board(n,w),cap) < cap) {
            mark_orbit(n,w,next.flag,size_of(w)==1 ? 1 : 2);
            next.representative.push_back(w);
        }
    }
    return next;
}

std::uint64_t pair_key(Mask word, int i, int j) {
    if (i>j) std::swap(i,j);
    return ((std::uint64_t(word) << 5 | i) << 5) | j;
}

void register_edge(Marked& good, int n, Mask w, int i, int j) {
    Mask mirror = reflect_word(n,w);
    for (int r=0; r<n; ++r) {
        good.insert(pair_key(rotate_word(n,w,r), (i+r)%n, (j+r)%n));
        good.insert(pair_key(rotate_word(n,mirror,r), (n-i+r)%n, (n-j+r)%n));
    }
}

Marked small_one_edits(int n, const LowCircular& low, unsigned cap) {
    Marked good;
    for (Mask w : low.representative) {
        Board board = circular_board(n,w);
        Apex apex(board);
        Mask signs = signs_of(n,w);
        for (int b=0; b<n; ++b) for (int lift=0; lift<2; ++lift) {
            Mask before = full_mask(b);
            Mask q = (full_mask(n)^before) ^ signs ^ (lift ? full_mask(n) : 0);
            Mask new_signs = (signs&before) | ((signs&~before) << 1) | (Mask(lift) << b);
            Mask expanded = word_of(n+1,new_signs);
            for (int j=0; j<n; ++j)
                if (apex.height(q ^ (1u << j)) < cap)
                    register_edge(good,n+1,expanded,b,j+(j>=b));
        }
    }
    return good;
}

struct Totals {
    long boundary = 0, candidates = 0, hits = 0;
};

Totals search(int n, unsigned target_height, const LowCircular& low) {
    Marked good = small_one_edits(n-2,low,target_height+1);
    Flags seen(1u << n);
    Totals count;
    for (Mask w=1; w<seen.size(); ++w) {
        if (!(size_of(w)&1) || seen[w]) continue;
        mark_orbit(n,w,seen,1);
        std::vector<Mask> low_pair(n), nontransitive(n), dropped(n);
        for (int i=0; i<n; ++i) {
            dropped[i] = erase_site(n,w,i);
            for (int j=i+1; j<n; ++j) {
                int flag = low.flag[erase_site(n-1,dropped[i],j-1)];
                if (!flag) continue;
                low_pair[i] |= 1u << j; low_pair[j] |= 1u << i;
                if (flag == 2) {
                    nontransitive[i] |= 1u << j; nontransitive[j] |= 1u << i;
                }
            }
        }
        auto small_after_delete = [&](int v,int a,int b) {
            return good.count(pair_key(dropped[v],a-(a>v),b-(b>v)));
        };
        auto parent = circular_board(n,w);
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            // The minimum endpoint belongs to the first pair. This breaks
            // symmetry between edits without quotienting the marked vertices.
            Mask options = low_pair[i] & low_pair[j] & ~full_mask(i+1);
            for (Mask left=options; left; left &= left-1) {
                int x = lowest(left);
                for (Mask right=left&(left-1); right; right &= right-1) {
                    int y = lowest(right);
                    if (!((nontransitive[i]|nontransitive[j]) & ((1u<<x)|(1u<<y)))) continue;
                    ++count.boundary;
                    if (!small_after_delete(i,x,y) || !small_after_delete(j,x,y) ||
                        !small_after_delete(x,i,j) || !small_after_delete(y,i,j)) continue;
                    ++count.candidates;
                    auto edited = parent;
                    flip(edited,i,j); flip(edited,x,y);
                    if (capped_height(edited,target_height+1) == target_height) {
                        ++count.hits;
                        std::cout << "hit " << n << " " << w << " " << i << " "
                                  << j << " " << x << " " << y << '\n';
                    }
                }
            }
        }
    }
    return count;
}

unsigned literal_height(const Board& out) {
    int n=out.size();
    std::vector<unsigned> end((1<<n)*n);
    for (Mask set=1; set<=full_mask(n); ++set) for (Mask p=set; p; p &= p-1) {
        int v=lowest(p);
        Mask prev = set ^ (1u<<v);
        unsigned ways = !prev;
        for (Mask b=prev & ~out[v]; b; b &= b-1) ways += end[prev*n+lowest(b)];
        end[set*n+v] = ways;
    }
    return std::accumulate(end.end()-n,end.end(),0u);
}

Board shadow(int n, int u) {
    std::vector<int> p(n);
    Board out(n);
    for (int& v:p) { v=u; u=int(Count(61090)*u%65537); }
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
        if (int s=(p[j]-p[i]+65537)%65537; s>0 && s<=32768) out[i] |= 1u << j;
    return out;
}

void controls() {
    for (int n=2; n<=6; ++n) {
        Mask last = 1u << (n*(n-1)/2);
        for (Mask t=0; t<last; ++t) {
            Board out(n); int e=0;
            for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
                if ((t >> e++) & 1u) out[i] |= 1u<<j; else out[j] |= 1u<<i;
            }
            check(literal_height(out) == capped_height(out,500000),"twin run count");
        }
    }
    for (int n=3; n<=8; ++n) {
        unsigned cutoff = 36;
        LowCircular low{Flags(1u<<n),{}};
        Flags seen(1u<<n);
        for (Mask w=1; w<seen.size(); ++w) if ((size_of(w)&1) && !seen[w]) {
            mark_orbit(n,w,seen,1);
            if (literal_height(circular_board(n,w)) < cutoff) low.representative.push_back(w);
        }
        auto good = small_one_edits(n,low,cutoff);
        for (Mask w=1; w<(1u<<(n+1)); ++w) if (size_of(w)&1) {
            auto a=circular_board(n+1,w);
            for (int i=0; i<=n; ++i) {
                auto b = circular_board(n,erase_site(n+1,w,i));
                for (int x=0; x<=n; ++x) for (int y=0; y<=n; ++y)
                    if (x!=i && y!=i)
                        check(((a[x]>>y) & 1u) ==
                              ((b[x-(x>i)]>>(y-(y>i))) & 1u),"literal deletion");
                for (int j=i+1; j<=n; ++j) {
                    flip(a,i,j);
                    bool actual = literal_height(a) < cutoff;
                    flip(a,i,j);
                    check(actual == bool(good.count(pair_key(w,i,j))),"marked edge orbit");
                }
            }
        }
    }
    auto chain = [](int n,int u,const std::vector<std::pair<int,int>>& edits,
                    const std::vector<unsigned>& expected) {
        Board board = shadow(n,u);
        std::vector<unsigned> sequence{literal_height(board)};
        for (auto [i,j] : edits) {
            flip(board,i,j);
            sequence.push_back(literal_height(board));
        }
        check(sequence == expected,"three-edit chain");
    };
    chain(13,153,{{6,9},{12,1},{12,0}},{92355,89591,60077,57351});
    chain(12,58,{{6,1},{2,4},{2,7}},{149453,134155,123517,114695});
    chain(12,147,{{8,0},{11,1},{11,10}},{305653,284699,280691,229383});
    Board board=shadow(13,39);
    flip(board,5,10); flip(board,12,11);
    check(literal_height(board)==458759 && capped_height(board,458760)==458759,
          "known disjoint septuple");
    std::cout << "Small literal checks and all four clock witnesses passed\n";
}

int main(int argc,char** argv) {
    for (int i=0; i<26; ++i) {
        binomial[i][0]=binomial[i][i]=1;
        for (int j=1; j<i; ++j) binomial[i][j]=binomial[i-1][j]+binomial[i-1][j-1];
    }
    if (argc==2 && std::string(argv[1])=="--controls") { controls(); return 0; }
    int k=argc>1 ? std::stoi(argv[1]) : 13;
    int first=argc>2 ? std::stoi(argv[2]) : 17;
    int last=argc>3 ? std::stoi(argv[3]) : k+6;
    if (k<2 || k>16 || first<4 || first>last || last>21 || last>k+6) return 2;
    unsigned goal=7*((1u<<k)+1);
    LowCircular low{Flags{0,1},{1}};
    for (int d=2; d<=last-2; ++d) {
        low=next_level(d,low.flag,goal+1);
        if (d+2<first) continue;
        auto tally=search(d+2,goal,low);
        std::cout << "k " << k << " n " << d+2 << " low " << low.representative.size()-1
                  << " cross " << tally.boundary << " full " << tally.candidates
                  << " hits " << tally.hits << std::endl;
    }
    return 0;
}
