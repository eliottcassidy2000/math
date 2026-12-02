// Exact continuation test for the prescribed F_49 stars in PG(3,7).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint64_t;
using Count = std::uint64_t;
using Perm = std::array<int,8>;
using Domains = std::array<Mask,40>;
constexpr Mask bit(int x) { return Mask(1) << x; }
int first(Mask mask) { return __builtin_ctzll(mask); }
void require(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }

struct Hole {
    int representative, direction, weighted_offset;
    Mask points = 0;
    Domains allowed{};
};

struct Chart {
    bool free_intercepts;
    int add[49][49], sub[49][49], mul[49][49], conjugate[49], norm[49];
    int unit[8], slope[40], value[40][49][8];
    Domains initial{};
    std::vector<Hole> holes[8][8];
    int power(int x,int n) const {
        int a=1;
        for(int i=0;i<n;++i) a=mul[a][x];
        return a;
    }
    explicit Chart(bool free_intercepts) : free_intercepts(free_intercepts) {
        for(int x=0;x<49;++x) for(int y=0;y<49;++y) {
            int a=x%7, b=x/7, c=y%7, d=y/7;
            add[x][y]=(a+c)%7+7*((b+d)%7);
            sub[x][y]=(a-c+7)%7+7*((b-d+7)%7);
            mul[x][y]=(49+a*c-b*d)%7+7*((a*d+b*c)%7);
        }
        for(int x=0;x<49;++x) {
            norm[x]=(x%7*(x%7)+x/7*(x/7))%7;
            conjugate[x]=x%7+7*((7-x/7)%7);
        }
        for(int i=0;i<8;++i) unit[i]=power(16,i);
        int ns=0;
        for(int a=1;a<49;++a) if(norm[a]!=1) slope[ns++]=a;
        require(ns==40,"slope count");
        for(int i=0;i<40;++i) for(int b=free_intercepts ? 0 : 1;b<49;++b) {
            bool ok=true;
            for(int w=0;w<8;++w) {
                value[i][b][w]=add[mul[slope[i]][unit[w]]][b];
                if(value[i][b][w]<2) ok=false;
            }
            if(ok) initial[i]|=bit(b);
        }
        for(int w=0;w<8;++w) for(int j=0;j<8;++j) {
            int D=unit[(j+8-w)%8], direction=1;
            while(power(direction,6)!=D) ++direction;
            Mask seen=0;
            for(int c=0;c<49;++c) if(!(seen&bit(c))) {
                Hole h{c,direction,mul[unit[w]][sub[conjugate[c]][mul[D][c]]]};
                for(int t=0;t<7;++t) h.points|=bit(add[c][mul[t][direction]]);
                seen|=h.points;
                if(h.points&3) continue;   // Both marked affine lines must survive.
                for(int i=0;i<40;++i) for(Mask bs=initial[i];bs;bs&=bs-1) {
                    int b=first(bs);
                    if(!(h.points&bit(value[i][b][w]))) h.allowed[i]|=bit(b);
                }
                holes[w][j].push_back(h);
            }
        }
    }
    bool direction_moment(const Perm& p) const {
        int sum=0;
        for(int i=0;i<8;++i) sum=add[sum][unit[(i+p[i])%8]];
        return sum==0;
    }
    Count boundary_profiles(const Perm& p) const {
        // Independently count all offsets before applying any restrictions to slope domains.
        std::array<Count,49> ways{};
        ways[0]=1;
        for(int w=0;w<8;++w) {
            std::array<Count,49> next{};
            for(int u=0;u<49;++u) for(const Hole& h:holes[w][p[w]])
                next[add[u][h.weighted_offset]]+=ways[u];
            ways=next;
        }
        return ways[0];
    }
};

std::set<Perm> dihedral_orbit(const Perm& p) {
    std::set<Perm> result;
    for(int k=0;k<8;++k) for(int sign:{-1,1}) {
        Perm image{};
        for(int i=0;i<8;++i) image[(k+sign*i+16)%8]=(k+sign*p[i]+16)%8;
        result.insert(image);
    }
    return result;
}

// Algorithm X: an exact-cover row uses one slope and one point in each of eight slices.
struct ExactCover {
    static constexpr int columns=360, capacity=columns+1+9*40*49;
    std::array<int,capacity> left,right,up,down,column,tag;
    std::array<int,columns+1> size;
    std::array<int,40> selected{};
    int next;
    Count nodes=0;
    void reset() {
        for(int c=0;c<=columns;++c) {
            left[c]=c-1;right[c]=c+1;up[c]=down[c]=column[c]=c;size[c]=0;
        }
        left[0]=columns;right[columns]=0;next=columns+1;
    }
    void insert(const std::array<int,9>& cols,int label) {
        int start=next;
        for(int c:cols) {
            int j=next++;
            column[j]=c;tag[j]=label;down[j]=c;up[j]=up[c];down[up[c]]=j;up[c]=j;
            ++size[c];left[j]=j-1;right[j]=j+1;
        }
        right[next-1]=start;left[start]=next-1;
    }
    void cover(int c) {
        left[right[c]]=left[c];right[left[c]]=right[c];
        for(int i=down[c];i!=c;i=down[i]) for(int j=right[i];j!=i;j=right[j]) {
            up[down[j]]=up[j];down[up[j]]=down[j];--size[column[j]];
        }
    }
    void uncover(int c) {
        for(int i=up[c];i!=c;i=up[i]) for(int j=left[i];j!=i;j=left[j]) {
            ++size[column[j]];up[down[j]]=j;down[up[j]]=j;
        }
        left[right[c]]=c;right[left[c]]=c;
    }
    bool solve(int depth=0) {
        ++nodes;
        int c=-1,best=10000;
        for(int j=right[0];j;j=right[j]) if(size[j]<best) {
            c=j;best=size[j];if(!best) return false;
        }
        if(c<0) { require(depth==40,"incorrect cover size");return true; }
        cover(c);
        for(int r=down[c];r!=c;r=down[r]) {
            selected[depth]=tag[r];
            for(int j=right[r];j!=r;j=right[j]) cover(column[j]);
            if(solve(depth+1)) return true;
            for(int j=left[r];j!=r;j=left[j]) uncover(column[j]);
        }
        uncover(c);
        return false;
    }
};

// Direct PG(3,7) check of a returned cover. Canonical projective point labels
// divide the four coordinates by their first nonzero entry in F_7.
int point(int x,int y) {
    std::array<int,4> v{x%7,x/7,y%7,y/7};
    int a=*std::find_if(v.begin(),v.end(),[](int n){return n!=0;});
    int inv=1;
    while(a*inv%7!=1) ++inv;
    int label=0;
    for(int t:v) label=7*label+(t*inv)%7;
    return label;
}
using Line=std::set<int>;
void verify_partition(const std::vector<Line>& lines) {
    require(lines.size()==50,"incorrect number of projective lines");
    std::set<int> used;
    for(const auto& line:lines) {
        require(line.size()==8,"incorrect projective line size");
        for(int pt:line) require(used.insert(pt).second,"repeated projective point");
    }
    require(used.size()==400,"incomplete projective partition");
}
Line affine_line(const Chart& f,int a,int b) {
    Line L;
    for(int x=1;x<49;++x) L.insert(point(x,f.add[f.mul[a][x]][f.mul[b][f.conjugate[x]]]));
    return L;
}

struct ProfileSearch {
    const Chart& f;
    const Perm& p;
    ExactCover solver;
    Perm choice{};
    Count viable=0;
    ProfileSearch(const Chart& chart,const Perm& direction):f(chart),p(direction) {}
    const Hole& selected_hole(int w) const { return f.holes[w][p[w]][choice[w]]; }
    void verify_witness() const {
        std::vector<Line> lines{affine_line(f,0,0),affine_line(f,0,1)};
        for(int tag:solver.selected) {
            int a=f.slope[tag/49],b=tag%49;
            require(f.free_intercepts || b!=0,"unpermitted old centre");
            lines.push_back(affine_line(f,a,b));
            std::cerr<<" a="<<a<<",b="<<b;
        }
        std::cerr<<"\n";
        for(int w=0;w<8;++w) {
            const Hole& h=selected_hole(w);
            int x=1;
            while(f.mul[f.unit[w]][f.conjugate[x]]!=x) ++x;
            int y=f.mul[h.representative][f.conjugate[x]],v=f.mul[h.direction][f.conjugate[x]];
            Line L;
            for(int t=0;t<7;++t) for(int s=0;s<7;++s) if(t||s)
                L.insert(point(f.mul[t][x],f.add[f.mul[t][y]][f.mul[s][v]]));
            lines.push_back(L);
        }
        verify_partition(lines);
    }
    bool test(const Domains& domains) {
        ++viable;
        int id[8][49]{},count=40;
        for(int w=0;w<8;++w) for(int z=2;z<49;++z)
            if(!(selected_hole(w).points&bit(z))) id[w][z]=++count;
        require(count==360,"incorrect slice size");
        solver.reset();
        for(int i=0;i<40;++i) for(Mask available=domains[i];available;available&=available-1) {
            int b=first(available);
            std::array<int,9> cols;cols[0]=i+1;
            for(int w=0;w<8;++w) cols[w+1]=id[w][f.value[i][b][w]];
            solver.insert(cols,i*49+b);
        }
        if(!solver.solve()) return false;
        verify_witness();
        return true;
    }
    bool enumerate(const Domains& domains,int w=0,int sum=0) {
        if(w==8) return test(domains);   // Zero sum has already been enforced.
        const auto& pool=f.holes[w][p[w]];
        for(unsigned i=0;i<pool.size();++i) {
            const Hole& h=pool[i];
            int next_sum=f.add[sum][h.weighted_offset];
            if(w==7 && next_sum!=0) continue;
            Domains next;
            bool ok=true;
            for(int a=0;a<40;++a) {
                next[a]=domains[a]&h.allowed[a];
                if(!next[a]) {ok=false;break;}
            }
            choice[w]=i;
            if(ok && enumerate(next,w+1,next_sum)) return true;
        }
        return false;
    }
};

int main(int argc,char** argv) {
    bool free_intercepts = argc > 1 && std::string(argv[1]) == "--free-intercepts";
    if (free_intercepts) { --argc; ++argv; }
    int start=argc>1?std::stoi(argv[1]):0,stop=argc>2?std::stoi(argv[2]):109;
    require(argc<=3 && 0<=start && start<stop && stop<=109,"usage: spread_exact [--free-intercepts] [start stop], half-open range 0..109");
    Chart f(free_intercepts);
    std::vector<Line> control;
    for(int a=0;a<49;++a) control.push_back(affine_line(f,a,0));
    Line vertical;for(int y=1;y<49;++y) vertical.insert(point(0,y));
    control.push_back(vertical);verify_partition(control);

    Count weighted_directions=0, weighted_offsets=0;
    Perm p{0,1,2,3,4,5,6,7};
    int index=0;
    std::cout<<"orbit\tdirection\tsize\toffsets\tviable\tnodes\thit\n";
    do {
        if(!f.direction_moment(p)) continue;
        const auto orbit=dihedral_orbit(p);
        if(p!=*orbit.begin()) continue;
        const Count offsets=f.boundary_profiles(p);
        weighted_directions+=orbit.size();
        weighted_offsets+=orbit.size()*offsets;
        if(index>=start && index<stop) {
            ProfileSearch search(f,p);
            bool hit=search.enumerate(f.initial);
            std::cout<<index<<"\t";
            for(int j:p) std::cout<<j;
            std::cout<<"\t"<<orbit.size()<<"\t"<<offsets<<"\t"<<search.viable<<"\t"
                     <<search.solver.nodes<<"\t"<<hit<<std::endl;
        }
        ++index;
    } while(std::next_permutation(p.begin(),p.end()));
    require(index==109 && weighted_directions==1320 && weighted_offsets==12966509,
            "direction or offset moment census failed");
}
