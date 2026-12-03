// C++17. Stdin takes gentourng's upper-triangle ASCII, one strong tournament per line.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Board = std::vector<unsigned>;
using Count = std::int64_t;
using Triple = std::array<int, 3>;
const std::array<int,8> weights = {0,25,234,954,2160,2880,2160,720};

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

Count height(const Board& rows) {
    const int n = rows.size(), limit = 1 << n;
    std::vector<Count> starts(limit * n);
    for (int mask = 1; mask < limit; ++mask) {
        for (unsigned vertices = mask; vertices; vertices &= vertices - 1) {
            const int v = __builtin_ctz(vertices), rest = mask ^ (1 << v);
            Count total = rest == 0;
            for (unsigned next = rest & rows[v]; next; next &= next - 1)
                total += starts[rest*n + __builtin_ctz(next)];
            starts[mask*n + v] = total;
        }
    }
    return std::accumulate(starts.end() - n, starts.end(), Count(0));
}

int affine(int mask, int multiplier, int offset) {
    int result = 0;
    for (int i = 0; i < 7; ++i) {
        if ((mask >> i) & 1) result |= 1 << ((multiplier*i + offset) % 7);
    }
    return result;
}

Board paired_board(const Triple& t) {
    Board rows(14);
    for (int i = 0; i < 7; ++i) for (int j = 0; j < 7; ++j) {
        const int d = (j - i + 7) % 7;
        if (t[0] >> d & 1) rows[i] |= 1 << j;
        if (t[1] >> d & 1) rows[7+i] |= 1 << (7+j);
        if (t[2] >> d & 1) rows[i] |= 1 << (7+j);
        else rows[7+j] |= 1 << i;
    }
    return rows;
}

Board separated(Board rows, int side) {
    rows.push_back(0);
    for (int i = 0; i < 14; ++i) {
        if (i/7 == side) rows[14] |= 1 << i;
        else rows[i] |= 1 << 14;
    }
    return rows;
}

bool prime(Count n) {
    if (n < 2) return false;
    for (Count d = 2; d*d <= n; ++d) if (n % d == 0) return false;
    return true;
}

void two_orbits() {
    std::set<Triple> unseen;
    std::vector<int> skew;
    for (int s = 0; s < 128; ++s)
        if (!(s&1) && (s ^ affine(s,6,0)) == 126) skew.push_back(s);
    for (int a : skew) for (int b : skew) for (int c = 0; c < 128; ++c)
        unseen.insert({a,b,c});
    require(unseen.size() == 8192, "universe");
    Count pair_min = 1000000000, apex_min = pair_min;
    int representatives = 0, mixed = 0, prime_encodings = 0;
    std::set<Count> prime_heights;
    while (!unseen.empty()) {
        Triple t = *unseen.begin();
        int multiplicity = 0;
        for (int p = 1; p < 7; ++p) for (int q = 0; q < 7; ++q)
            for (int dual = 0; dual <= 1; ++dual) {
                int a = affine(t[0],p,0), b = affine(t[1],p,0), c = affine(t[2],p,q);
                if (dual) { a ^= 126; b ^= 126; c ^= 127; }
                multiplicity += unseen.erase({a,b,c});
                multiplicity += unseen.erase({b,a,127 ^ affine(c,6,0)});
            }
        ++representatives;
        if (t[2] == 0 || t[2] == 127) continue;
        ++mixed;
        const Board rows = paired_board(t);
        Count h = height(rows);
        require(h % 7 == 0, "free path action");
        pair_min = std::min(pair_min, h/7);
        for (int side = 0; side <= 1; ++side) {
            Count extended = height(separated(rows,side));
            require(extended % 7 == 0, "free path action with fixed apex");
            apex_min = std::min(apex_min, extended/7);
        }
        if (prime(h/7)) { prime_heights.insert(h/7); prime_encodings += multiplicity; }
    }
    require(representatives == 70 && mixed == 62 && prime_encodings == 672, "orbit census");
    require(prime_heights == std::set<Count>({2158693,2163467,3513421,3520009,3550843}),
            "prime cofactors");
    require(pair_min == 671191 && apex_min == 2916837, "extension floors");
    require(height(paired_board({14,42,3})) == 7*2158693, "least coupled prime witness");
    std::cout << "8192 encodings, 70 representatives. Mixed pair and separator minima: "
              << pair_min << " and " << apex_min << ".\n";
}

void skeletons(const Board& rows, int root, unsigned unused, int last, int visits,
               std::array<Count,8>& counts) {
    if (!unused) ++counts[visits];
    unsigned legal = last < 0 ? (1u << rows.size()) - 1 : rows[last];
    for (unsigned remaining = unused & legal; remaining; remaining &= remaining - 1) {
        int v = __builtin_ctz(remaining);
        skeletons(rows,root,unused^(1u<<v),v,visits,counts);
    }
    if (visits < 7 && (legal >> root & 1))
        skeletons(rows,root,unused,root,visits+1,counts);
}

Board tail_witness(const std::string& bits, int slot, int root, unsigned mask,
                   const std::array<Count,4>& expected, Count target) {
    int qsize=1;
    while (qsize*(qsize-1)/2 < int(bits.size())) ++qsize;
    Board q(qsize);
    for (int i=0,k=0; i<qsize; ++i) for (int j=i+1; j<qsize; ++j, ++k) {
        if (bits[k]=='1') q[i] |= 1 << j;
        else q[j] |= 1 << i;
    }
    std::vector<int> sites(7,slot);
    for (int v=0; v<qsize; ++v) if (v!=slot) sites.push_back(v);
    const int n=sites.size();
    Board rows(n), reversed(n), deleted(n-1);
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
        if (i==j) continue;
        bool arc = sites[i]==sites[j] ? (j-i+7)%7<=3 : (q[sites[i]]>>sites[j])&1;
        if (arc) {
            rows[i] |= 1 << j;
            reversed[j] |= 1 << i;
            if (i!=root && j!=root) deleted[i-(i>root)] |= 1u << (j-(j>root));
        }
    }
    const int full=(1<<n)-1;
    std::vector<Count> paths((1<<n)*n);
    for (int m=1; m<=full; ++m) for (unsigned left=m; left; left&=left-1) {
        int v=__builtin_ctz(left), rest=m^(1<<v);
        Count total=rest==0;
        for (unsigned nxt=rest&reversed[v]; nxt; nxt&=nxt-1) total+=paths[rest*n+__builtin_ctz(nxt)];
        paths[m*n+v]=total;
    }
    Count h=height(rows), e=paths[full*n+root], d=height(deleted);
    Board bridge=rows;
    for (int i=0; i<n; ++i) if (i!=root) bridge[i] |= 1<<n;
    bridge.push_back(1<<root);
    Count R=height(bridge)-h+e;
    require(std::array<Count,4>({h,R,e,d})==std::array<Count,4>({
        7*expected[0],7*expected[1],7*expected[2],7*expected[3]}), "initial fixed-port coordinates");
    int order=n;
    for (; mask; mask>>=1) {
        if (mask&1) { h+=R-e; R=2*R-d; e=d; }
        else { R*=2; e=0; }
        if (order<18) {
            for (int i=0; i<order; ++i) if (!(mask&1) || i!=root) rows[i] |= 1u<<order;
            rows.push_back((mask&1) ? 1u<<root : 0);
            require(height(rows)==h, "literal tail prefix");
        }
        ++order;
    }
    require(h==7*target, "prime septuple tail endpoint");
    return order==int(rows.size()) ? rows : Board{};
}

void possible_skeletons(int slot, int left, std::array<int,8>& terms,
                        std::set<std::array<int,8>>& solutions) {
    if (slot==8) {
        if (!left && terms[1]%2 && terms[2]) solutions.insert(terms);
        return;
    }
    for (int n=0; n<=left/weights[slot]; ++n) {
        terms[slot]=n;
        possible_skeletons(slot+1,left-n*weights[slot],terms,solutions);
    }
}

void near_endpoint(Board rows, Count target) {
    const int n=rows.size();
    std::vector<std::pair<int,int>> edges;
    for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) edges.emplace_back(i,j);
    std::vector<std::array<int,7>> rotate(edges.size());
    for (size_t i=0; i<edges.size(); ++i) for (int k=0; k<7; ++k) {
        auto [a,b]=edges[i];
        if (a<7) a=(a+k)%7;
        if (b<7) b=(b+k)%7;
        if (a>b) std::swap(a,b);
        rotate[i][k]=std::find(edges.begin(),edges.end(),std::make_pair(a,b))-edges.begin();
    }
    auto flip=[&](int i) { auto [a,b]=edges[i]; rows[a]^=1<<b; rows[b]^=1<<a; };
    require(n==15 && edges.size()==105 && height(rows)==target+12, "same-host search setup");
    int tested[2]={0,0};
    Count minerr[2]={target,target};
    for (size_t i=0; i<edges.size(); ++i) {
        flip(i);
        if (int(i)==*std::min_element(rotate[i].begin(),rotate[i].end())) {
            Count h=height(rows);
            minerr[0]=std::min(minerr[0],h>target?h-target:target-h);
            ++tested[0];

        }
        for (size_t j=i+1; j<edges.size(); ++j) {
            bool first=true;
            for (int k=1;k<7;k++){
                auto [a,b]=std::minmax(rotate[i][k],rotate[j][k]);
                if (std::make_pair(a,b)<std::make_pair(int(i),int(j))) first=false;
            }
            if (!first) continue;
            flip(j);
            Count h=height(rows);
            minerr[1]=std::min(minerr[1],h>target?h-target:target-h);
            ++tested[1];

            flip(j);
        }
        flip(i);
    }
    require(tested[0]==39 && tested[1]==1104 && minerr[0]==12 && minerr[1]==492, "physical flip census");
    std::cout<<"one/two-flip census: "<<tested[0]<<","<<tested[1]<<" representatives; best errors "
             << minerr[0]<<","<<minerr[1]<<"\n";
}

int main() {
    two_orbits();
    auto small_prime = tail_witness("1110011111111110001111111111",1,7,1,{20807,81239,125,575},101921);
    tail_witness("111010111011111110111",3,10,183,{60981,67788,3776,4051},11781841);
    tail_witness("1101111101",3,10,36,{4473,4523,777,827},163993);
    tail_witness("111110111011111111111",2,10,1,{36813,40221,11497,13201},65537);
    tail_witness("110111111011111110111",0,7,1099757,{11787,21309,1345,2481},21474836633LL);
    near_endpoint(small_prime,7*101921-12);
    std::array<int,8> terms{};
    std::set<std::array<int,8>> solutions;
    possible_skeletons(1,2713,terms,solutions);
    require(solutions == std::set<std::array<int,8>>({
        {0,43,7,0,0,0,0,0}, {0,61,1,1,0,0,0,0}, {0,61,2,0,0,0,0,1}
    }), "nonnegative solutions at 2713");
    std::string word;
    std::array<int,9> cases{},classes{};
    std::array<int,9> expected = {0,0,0,1,1,6,35,353,6008};
    while (std::cin >> word) {
        unsigned n = 3;
        while (n*(n-1)/2 < word.size()) ++n;
        require(n <= 8 && word.size() == n*(n-1)/2, "input size");
        ++classes[n];
        Board rows(n);
        for (unsigned i = 0, k = 0; i < n; ++i) for (unsigned j = i+1; j < n; ++j, ++k) {
            require(word[k] == '0' || word[k] == '1', "input bit");
            if (word[k] == '1') rows[i] |= 1 << j;
            else rows[j] |= 1 << i;
        }
        Count h = height(rows);
        if (h != 43 && h != 61) continue;
        ++cases[n];
        for (unsigned root = 0; root < n; ++root) {
            std::array<Count,8> counts{};
            skeletons(rows,root,((1u<<n)-1)^(1u<<root),-1,0,counts);
            require(counts[1] == h, "one-visit control");
            require(std::inner_product(weights.begin(),weights.end(),counts.begin(),Count(0)) != 2713,
                    "2713 has a carousel skeleton");
        }
    }
    require(classes == expected, "pipe all strong tournaments of orders 3 through 8");
    require(cases == std::array<int,9>({0,0,0,0,0,0,2,3,4}), "43/61 strong counts");
    std::cout << "All 9 candidate strong quotients rejected at 2713.\n";
}
