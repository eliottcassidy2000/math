// Finish each surviving 5-by-7 return graph by all internal orientations.
// Usage: FILTER-endpoint <candidate-rows-file> <signed-retained-file>
#define main inherited_group_main
#include "../chanpak_63_group_actions_20261129/group_extensions.cpp"
#undef main
#include <fstream>
#include <sstream>

using NarrowMatrix = std::array<int,7>;
using ProfileRow = std::array<int,8>;

NarrowMatrix read_return(const std::string& word) {
    if(word.size()!=12 || word[0]!='K') std::abort();
    NarrowMatrix x{};
    int p=0;
    for(int j=1;j<12;++j) for(int i=0;i<j;++i,++p) {
        if(!(((word[1+p/6]-63)>>(5-p%6)) & 1)) continue;
        if(i>=5 || j<5) std::abort();
        x[j-5]|=1<<i;
    }
    return x;
}

std::array<int,21> cofactors(const NarrowMatrix& x) {
    std::array<int,21> result{};
    int pair=0;
    for(int a=0;a<7;++a) for(int b=a+1;b<7;++b,++pair) {
        std::array<int,5> cols{0,1,2,3,4};
        do {
            int k=0;
            bool good=true;
            for(int j=0;j<7;++j) if(j!=a && j!=b)
                good &= bool(x[j] & (1<<cols[k++]));
            result[pair]+=good;
        } while(std::next_permutation(cols.begin(),cols.end()));
    }
    return result;
}

void solve(int id,const std::string& word,const ProfileRow& target) {
    NarrowMatrix x=read_return(word);
    const auto co=cofactors(x);
    int wide=0, boards=0, hits=0, closest=-1;
    auto orient=[](Rows& a,int i,int j,bool forward) {
        if(forward) a[i]|=1<<j;
        else a[j]|=1<<i;
    };
    for(int mask=0;mask<(1<<21);++mask) {
        Rows frame{}; int p=0;
        for(int i=0;i<7;++i) for(int j=i+1;j<7;++j)
            orient(frame,i,j,mask&(1<<p++));
        int value=0; p=0;
        for(int i=0;i<7;++i) for(int j=i+1;j<7;++j) {
            int a=hamming(frame[i]), b=hamming(frame[j]), both=hamming(frame[i]&frame[j]);
            value+=co[p++]*(a+b+a*b-both);
        }
        if(value!=target[6]) continue;
        ++wide;
        // The choice of the fifth narrow vertex is fixed. Its full contact mask
        // is passed to the height transform after orienting the other 12 sites.
        int last=1<<7; // every narrow vertex beats the mark at index 7
        for(int i=0;i<7;++i) {
            frame[7]|=1<<i; // mark beats the wide side
            for(int j=0;j<4;++j) orient(frame,i,8+j,x[i]&(1<<j));
            if(!(x[i]&(1<<4))) last|=1<<i;
        }
        for(int j=0;j<4;++j) frame[8+j]|=1<<7;
        for(int mask4=0;mask4<64;++mask4) {
            Rows a=frame;
            p=0;
            for(int i=8;i<12;++i) for(int j=i+1;j<12;++j)
                orient(a,i,j,mask4&(1<<p++));
            Profile profile;
            profile.calculate(a,12);
            for(int bits=0;bits<16;++bits) {
                ++boards;
                int h=profile.heights[last|(bits<<8)];
                if(closest<0 || std::abs(h-target[1])<std::abs(closest-target[1]))
                    closest=h;
                if(h==target[1] || h==target[1]+2) {
                    ++hits;
                    std::cout<<"B1 hit "<<id<<' '<<word<<" masks "<<mask<<' '<<mask4<<' '<<bits<<"\n";
                }
            }
        }
    }
    std::cout<<id<<' '<<word<<" B6-wide "<<wide<<" boards "<<boards<<" B1-hits "<<hits
             <<" closest-H "<<closest<<" targets "<<target[1]<<" "<<target[1]+2<<"\n";
    if(hits) throw std::runtime_error("found a width-one endpoint");
}

int main(int argc,char**argv) {
    if(argc!=3) return 1;
    std::ifstream rowfile(argv[1]), graphs(argv[2]);
    if(!rowfile || !graphs) return 1;
    std::vector<ProfileRow> rows;
    ProfileRow row;
    while(rowfile >> row[0]) {
        for(int i=1;i<=7;++i) if(!(rowfile>>row[i])) return 1;
        rows.push_back(row);
    }
    std::string line;
    while(std::getline(graphs,line)) {
        int id;std::string word;
        std::istringstream in(line);
        if(!(in>>id>>word)) return 1;
        solve(id,word,rows.at(id));
    }
}
