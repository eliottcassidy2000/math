// Star replacements on the published width-two 737 near miss.
// c++ -O3 -std=c++17 REPAIR.cpp -I/opt/homebrew/include -L/opt/homebrew/lib -lnauty -o /tmp/repair
#define main strong_extension_original_main
#include "../chanpak_63_group_actions_20261129/group_extensions.cpp"
#undef main
#include <sstream>
#include <limits>

namespace {
constexpr int order=11, mark=8, edge_a=3, edge_b=4;
constexpr int target_lower=32639, target_upper=32641;
const std::string seed="1010000000011000000010000000100100101000010010000011000";

Rows read_bits(const std::string& bits,int size) {
    Rows rows{};
    int k=0;
    for(int i=0;i<size;++i) for(int j=i+1;j<size;++j)
        if(bits[k++]=='1') rows[i]|=1<<j; else rows[j]|=1<<i;
    return rows;
}

Rows append(Rows rows, int n, int mask) {
    rows[n]=mask;
    for(int i=0;i<n;++i) if(!(mask&(1<<i))) rows[i]|=1<<n;
    return rows;
}

Rows restrict_rows(const Rows& rows, const std::vector<int>& vertices) {
    Rows restricted{};
    for(int i=0;i<int(vertices.size());++i) for(int j=0;j<int(vertices.size());++j)
        if(rows[vertices[i]]&(1<<vertices[j])) restricted[i]|=1<<j;
    return restricted;
}

// Insert the twin's contact immediately after the fixed vertices.
int expand(int mask, int fixed, int mark_position) {
    const int last=(1<<fixed)-1;
    return (mask&last) | (((mask>>mark_position)&1)<<fixed) | ((mask&~last)<<1);
}

struct Search {
    const Rows seed_rows=read_bits(seed,order);
    long long total=0, neutral=0, exact=0, exact_width_one=0;
    int best=std::numeric_limits<int>::max(), lower_best=-1;
    std::string witness;

    void pair(int a,int b) {
        std::vector<int> fixed_ids;
        int p[order]{};
        for(int i=0;i<order;++i) if(i!=a && i!=b) {
            p[i]=int(fixed_ids.size());
            fixed_ids.push_back(i);
        }
        const int n=int(fixed_ids.size()), mark_pos=p[mark];
        p[a]=n; p[b]=n+1;
        const Rows hi=restrict_rows(seed_rows,fixed_ids);
        Rows lo=hi;
        int first_toggle=0, second_toggle=0;
        int s=std::min(p[edge_a],p[edge_b]), t=std::max(p[edge_a],p[edge_b]);
        const int upper_arc=bool(seed_rows[p[edge_a]==t?edge_a:edge_b] &
                                 (1<<(p[edge_a]==s?edge_a:edge_b)));
        if(t<n) lo=flip(lo,s,t);
        if(t==n) first_toggle=1<<s;
        if(t==n+1) second_toggle=1<<s;
        const Rows hi2=append(hi,n,hi[mark_pos]);
        const Rows lo2=append(lo,n,lo[mark_pos]);
        for(int u=0;u<(1<<n);++u) {
            if(first_toggle && bool(u&first_toggle)!=upper_arc) continue;
            const Rows upper_base=append(hi2,n+1,expand(u,n,mark_pos));
            const Rows lower_base=append(lo2,n+1,expand(u^first_toggle,n,mark_pos));
            Profile upper,lower;
            upper.calculate(upper_base,n+2);
            if(upper_base==lower_base) lower=upper; else lower.calculate(lower_base,n+2);
            for(int v=0;v<(1<<(n+1));++v) {
                if(second_toggle && bool(v&second_toggle)!=upper_arc) continue;
                ++total;
                const int upper_count=upper.heights[expand(v,n,mark_pos)];
                if(upper_count!=target_upper) continue;
                ++neutral;
                const int lower_count=lower.heights[expand(v^second_toggle,n,mark_pos)];
                const int error=std::abs(lower_count-target_lower);
                if(error<best) {
                    best=error;
                    lower_best=lower_count;
                    std::ostringstream os;
                    os<<"mutable "<<a<<","<<b<<" masks "<<u<<","<<v;
                    witness=os.str();
                }
                if(error!=0) continue;
                ++exact;
                Profile width_one_hi,width_one_lo;
                width_one_hi.calculate(append(hi,n,u),n+1);
                width_one_lo.calculate(append(lo,n,u^first_toggle),n+1);
                const int hi1=width_one_hi.heights[v];
                const int lo1=width_one_lo.heights[v^second_toggle];
                exact_width_one+=(hi1==8129 && lo1==8127);
                std::cout<<"hit "<<a<<","<<b<<" masks "<<u<<","<<v
                         <<" lower1 "<<lo1<<" upper1 "<<hi1<<"\n";
            }
        }
    }
};

void append_probe(const Rows& hi) {
    Rows lo=flip(hi,edge_a,edge_b);
    Rows hi2=append(hi,order,hi[mark]);
    Rows lo2=append(lo,order,lo[mark]);
    Profile upper,lower;
    upper.calculate(hi2,order+1); lower.calculate(lo2,order+1);
    if(upper.h!=target_upper || lower.h!=31165 || !strong(hi2,order+1)) std::abort();
    int nearest_to_gain=std::numeric_limits<int>::max();
    int lower_delta=-1,upper_delta=-1,closest_mask=-1;
    int min_up=std::numeric_limits<int>::max(), max_up=0, hits=0;
    for(int mask=1;mask<(1<<order)-1;++mask) {
        const int m=expand(mask,order,mark);
        const int du=upper.heights[m]-upper.h, dl=lower.heights[m]-lower.h;
        if(du<=0) std::abort();
        min_up=std::min(min_up,du); max_up=std::max(max_up,du);
        hits+=(dl==1474);
        if(std::abs(dl-1474)<nearest_to_gain) {
            nearest_to_gain=std::abs(dl-1474);
            closest_mask=mask; upper_delta=du; lower_delta=dl;
        }
    }
    std::cout<<"single mixed insertion: min/max upper change "<<min_up<<","<<max_up
             <<"; exact lower change +1474: "<<hits<<"; closest lower change "<<lower_delta
             <<" at mask "<<closest_mask<<" with upper change "<<upper_delta<<"\n";
}

// These small flanks allow an independent direct permutation count.
int paths(const Rows& rows, std::vector<int> vertices, int root=-1) {
    int count=0;
    do {
        if(root>=0 && vertices.front()!=root) continue;
        bool legal=true;
        for(int i=1;i<int(vertices.size());++i)
            if(!(rows[vertices[i-1]]&(1<<vertices[i]))) {legal=false;break;}
        count+=legal;
    } while(std::next_permutation(vertices.begin(),vertices.end()));
    return count;
}

std::array<int,2> rooted_parities(const Rows& rows, int n, int root) {
    std::array<int,2> result{};
    for(int mask=0;mask<(1<<n);++mask) if(mask&(1<<root)) {
        std::vector<int> path, unused;
        for(int v=0;v<n;++v) ((mask&(1<<v))?path:unused).push_back(v);
        result[hamming(mask)%2]+=paths(rows,path,root)*paths(rows,unused);
    }
    return result;
}

// The second word is reversed because its stored paths start at the root.
void physical_correction(const std::string& left, int ra, const std::string& right, int rb) {
    const Rows a=read_bits(left,5), b=read_bits(right,6);
    const auto l=rooted_parities(a,5,ra), r=rooted_parities(b,6,rb);
    int baseline=0, other_without=0;
    for(int t=0;t<=1;++t) {
        const int offset=5+t, n=offset+6;
        Rows joined{};
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
            bool forward=true;
            if(j<5) forward=bool(a[i]&(1<<j));
            if(i>=offset) forward=bool(b[j-offset]&(1<<(i-offset)));
            if(forward) joined[i]|=1<<j; else joined[j]|=1<<i;
        }
        Profile p;
        p.calculate(joined,n);
        const int other=p.flipped(joined,ra,offset+rb);
        if(t==0) {
            baseline=p.h;
            other_without=other;
            if(other!=baseline+2*(l[0]*r[1]+l[1]*r[0])) std::abort();
        } else if(p.h!=baseline || other!=other_without+2*(l[0]*r[0]+l[1]*r[1])) {
            std::abort();
        }
        std::cout<<"physical correction; parity vectors "<<l[0]<<","<<l[1]<<" / "
                 <<r[0]<<","<<r[1]<<", gap width "<<t<<", before flip "<<p.h
                 <<", after flip "<<other<<"\n";
    }
}

}

int main(int argc,char** argv) {
    if(argc==3 && std::string(argv[1])=="--parity23") {
        const int n=std::atoi(argv[2]);
        if(n<1 || n>6) return 2;
        std::string bits;
        std::array<bool,24> found{};
        while(std::getline(std::cin,bits)) {
            if(int(bits.size())!=n*(n-1)/2) return 2;
            Rows rows=read_bits(bits,n);
            for(int root=0;root<n;++root) {
                const auto v=rooted_parities(rows,n,root);
                if(v[0]+v[1]==23) found[v[0]]=true;
            }
        }
        std::cout<<"strong order "<<n<<", start masses of sum 23:";
        for(int i=0;i<24;++i) if(found[i]) std::cout<<" ("<<i<<","<<23-i<<")";
        std::cout<<"\n";
        return 0;
    }
    if(argc!=1) return 2;
    physical_correction("1101111101",0,"110011110111111",2);
    physical_correction("1101111110",1,"101001111111111",1);
    Search search;
    append_probe(search.seed_rows);
    for(int a=0;a<order;++a) for(int b=a+1;b<order;++b)
        if(a!=mark && b!=mark) search.pair(a,b);
    std::cout<<"two-star presentations "<<search.total<<", upper neutral "<<search.neutral
             <<", exact width2 "<<search.exact<<", exact widths1&2 "<<search.exact_width_one
             <<"; closest lower "<<search.lower_best<<" (error "<<search.best<<") "<<search.witness<<"\n";
}
