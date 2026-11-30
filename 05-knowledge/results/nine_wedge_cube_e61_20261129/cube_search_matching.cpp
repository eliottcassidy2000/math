// Enumerate all squares on a rooted physical matching 01,23, for n up to ten.
// All remaining candidate independent axes are edges of the outside tournament.
#include "cube_search_tables.hpp"

#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>

struct Remap {
    std::array<int,4096> lower{}, upper{};
    explicit Remap(const std::vector<int>& destination) {
        std::array<int,16> nibble{};
        for (int x=0; x<16; ++x) for (int i=0; i<4; ++i) {
            nibble[x] |= ((x>>destination[i])&1)<<i;
        }
        for (int x=0; x<4096; ++x) {
            int y=0;
            for (int j=0; j<3; ++j) y |= nibble[(x>>(4*j))&15]<<(4*j);
            lower[x]=y;
            upper[x]=y<<12;
        }
    }
};

struct Square {
    int type, contacts, height;
};

std::vector<int> bottom_types() {
    std::vector<int> types, p={0,1,2,3};
    for (int word=0; word<64; ++word) {
        int least=word;
        do {
            if ((p[0]/2)!=(p[1]/2)) continue;
            int image=0;
            for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
                if (bool(word & edge_bit(i,j)) != (p[i]>p[j])) image |= edge_bit(p[i],p[j]);
            }
            least=std::min(least,image);
        } while (std::next_permutation(p.begin(),p.end()));
        if (word==least) types.push_back(word);
    }
    return types;
}

std::string upper_word(const Square& rec, int s, int m) {
    std::string output;
    for (int i=0; i<4+m; ++i) for (int j=i+1; j<4+m; ++j) {
        bool reversed;
        if (j<4) reversed=rec.type & edge_bit(i,j);
        else if (i>=4) reversed=s & edge_bit(i-4,j-4);
        else reversed=rec.contacts & (1<<(4*(j-4)+i));
        output+=reversed?'0':'1';
    }
    return output;
}

int main(int argc, char** argv) {
    int n=argc>1 ? std::atoi(argv[1]) : 10;
    if (n<6 || n>10) return 2;
    int m=n-4, limit=1<<(4*m);
    auto cores=classify(4), outer=classify(m);
    auto types=bottom_types();
    assert(types.size()==8);
    std::vector<Remap> maps;
    for (auto& r:cores) maps.emplace_back(r.destination);
    std::map<int,std::vector<Square>> sparse;
    int outer_count=0;
    for (int s=0; s<(int)outer.size(); ++s) if (outer[s].representative==s) {
        ++outer_count;
        std::array<std::vector<std::uint16_t>,64> tables;
        for (int b=0; b<64; ++b) if (cores[b].representative==b) {
            auto h=contact_heights(b,s,4,m);
            tables[b].assign(h.begin(),h.end());
        }
        for (int face:types) {
            const int e=edge_bit(0,1), f=edge_bit(2,3);
            const int corners[]={face,face^e,face^f,face^e^f};
            std::array<const std::vector<std::uint16_t>*,4> table;
            std::array<const Remap*,4> remap;
            for (int i=0; i<4; ++i) {
                table[i]=&tables[cores[corners[i]].representative];
                remap[i]=&maps[corners[i]];
            }
            for (int high=0; high<limit; high+=4096) {
                std::array<const std::uint16_t*,4> block;
                for (int i=0; i<4; ++i) block[i]=table[i]->data()+remap[i]->upper[high>>12];
                int size=std::min(limit-high,4096);
                for (int low=0; low<size; ++low) {
                    int h=block[0][remap[0]->lower[low]];
                    if (block[1][remap[1]->lower[low]]==h+2 && block[2][remap[2]->lower[low]]==h+2
                        && block[3][remap[3]->lower[low]]==h+4) {
                        sparse[s].push_back({face,high+low,h});
                    }
                }
            }
        }
    }
    std::map<int,std::unordered_map<Word,int>> look;
    for (auto& [s,rows]:sparse) for (auto rec:rows) {
        look[s][Word(rec.type)*limit+rec.contacts]=rec.height;
    }
    int roots=0, parallel=0, cubes=0;
    for (auto& [s,rows]:sparse) for (auto rec:rows) {
        ++roots;
        std::cout<<"S "<<n<<' '<<rec.height<<' '<<upper_word(rec,s,m)<<" 0 "<<(2*n-3)<<'\n';
        for (int j=0; j<m*(m-1)/2; ++j) {
            auto& iso=outer[s^(1<<j)];
            int y=0;
            for (int k=0; k<m; ++k) y|=((rec.contacts>>(4*iso.destination[k]))&15)<<(4*k);
            auto& row=look[iso.representative];
            auto it=row.find(Word(rec.type)*limit+y);
            if (it!=row.end() && it->second!=rec.height) {
                ++parallel;
                if (it->second==rec.height+2) ++cubes;
            }
        }
    }
    std::cout<<"# n rooted_types outside_types contact_assignments roots parallel_nonzero cubes\n";
    std::cout<<"# "<<n<<' '<<types.size()<<' '<<outer_count<<' '<<Word(types.size())*outer_count*limit
        <<' '<<roots<<' '<<parallel<<' '<<cubes<<'\n';
}
