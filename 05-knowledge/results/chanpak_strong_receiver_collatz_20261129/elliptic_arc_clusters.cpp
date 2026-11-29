// Both 11-adic digit clusters may acquire one backward arc of any length.
// Unsigned arithmetic evaluates the exact endpoint forms modulo 2^64.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
constexpr int lim = 54;
constexpr int width = 16;
using Row = std::array<U,width>;
using Matrix = std::array<Row,width>;
using Key = std::array<int,4>;
using Pair = std::array<std::array<U,6>,2>;
struct Case { Key key; int n,sign; };
using Covers = std::array<std::array<Row,lim>,lim>;

Covers make_covers() {
    std::array<Row,lim> onto{};
    std::array<std::array<U,lim>,lim> binomial{};
    onto[0][0] = 1;
    for(int k=0;k<lim;++k) {
        binomial[k][0]=binomial[k][k]=1;
        if(!k) continue;
        for(int j=1;j<k;++j) binomial[k][j]=binomial[k-1][j-1]+binomial[k-1][j];
        for(int r=1;r<width;++r) onto[k][r]=r*(onto[k-1][r]+onto[k-1][r-1]);
    }
    Covers out{};
    for(int n=1;n<lim;++n) for(int t=0;t<=std::max(0,n-2);++t) {
        out[n][t]=onto[n];
        for(int s=1;s<=t;s+=2) for(int r=1;r<width;++r)
            out[n][t][r] += 2*binomial[t][s]*onto[n-s-1][r];
    }
    return out;
}

U dot(const Row& a,const Row& b) {
    U h=0;
    for(int i=1;i<width;++i) h+=a[i]*b[i];
    return h;
}

Row project(const Matrix& m,const Row& left) {
    Row out{};
    for(int i=1;i<width;++i) for(int j=1;j<width;++j) out[j]+=m[i][j]*left[i];
    return out;
}

int main(int argc,char** argv) {
    if(argc!=4) throw std::invalid_argument("usage: program quotient-table outer-profiles candidate-file");
    std::array<std::ifstream,3> files{std::ifstream(argv[1]),std::ifstream(argv[2]),std::ifstream(argv[3])};
    for(auto& f:files) if(!f) throw std::runtime_error("could not open input");
    std::vector<std::array<Matrix,6>> words(512);
    std::string line;
    int rows_read=0;
    while(std::getline(files[0],line)) {
        std::istringstream in(line);
        int k,m,i,j; U c;
        in>>k>>m;
        if(!k) continue;
        while(in>>i>>j>>c) words[m][k-1][i][j]=c;
        ++rows_read;
    }
    if(rows_read!=6*512) throw std::runtime_error("incomplete quotient table");
    std::map<Key,Pair> profiles;
    while(std::getline(files[1],line)) {
        std::istringstream in(line);
        std::string tag; in>>tag;
        if(tag!="profile") continue;
        Key key;
        for(int& x:key) in>>x;
        for(auto& row:profiles[key]) for(U& x:row) in>>x;
    }
    std::vector<Case> cases;
    while(std::getline(files[2],line)) {
        std::istringstream in(line);
        std::string tag; in>>tag;
        if(tag!="open") continue;
        Case c;
        for(int& x:c.key) in>>x;
        in>>c.n>>c.sign;
        cases.push_back(c);
    }
    if(cases.size()!=51) throw std::runtime_error("expected the 51 prior cases");
    const auto covers=make_covers();
    const U midpoint = U(0)-(U(1)<<60); // 2^60 (2^61 - 1) in this ring
    U tested=0, first_hits=0, both_hits=0;
    for(const auto& c:cases) {
        const Pair& coeff=profiles.at(c.key);
        for(int m=0;m<512;++m) {
            std::array<Matrix,2> endpoint{};
            for(int h=0;h<2;++h) for(int r=0;r<6;++r) {
                for(int i=1;i<width;++i) for(int j=1;j<width;++j)
                    endpoint[h][i][j]+=coeff[h][r]*words[m][r][i][j];
            }
            const int rest=c.n-__builtin_popcount(static_cast<unsigned>(m));
            for(int a=1;a<rest;++a) {
                const int b=rest-a;
                for(int t=0;t<=std::max(0,a-2);++t) {
                    const auto first=project(endpoint[0],covers[a][t]);
                    for(int u=0;u<=std::max(0,b-2);++u) {
                        ++tested;
                        if(dot(first,covers[b][u])!=midpoint-c.sign) continue;
                        ++first_hits;
                        if(dot(project(endpoint[1],covers[a][t]),covers[b][u])!=midpoint+c.sign) continue;
                        ++both_hits;
                        std::cout<<"paired residue match "<<m<<" "<<a<<" "<<t<<" "<<b<<" "<<u<<"\n";
                    }
                }
            }
        }
    }
    std::cout<<"chart and cluster choices "<<tested<<" first endpoint "<<first_hits<<" paired endpoints "<<both_hits<<"\n";
}
