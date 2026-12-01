#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using U=uint64_t;
using Board=std::vector<uint32_t>;
uint32_t bit(int k){return 1u<<k;}
Board Ord(Board a,const Board& b) {
    int k=a.size();
    for(auto &row:a) row|=(bit(b.size())-1)<<k;
    for(auto row:b)a.push_back(row<<k);
    return a;
}
Board build(Board b,int m,int switches){
    Board r=Ord(Board{0},b);
    int start=r.size();
    for(int i=0;i<m;++i)r=Ord(r,Board{0});
    for(int i=0;i<m;++i)if(switches&bit(i)){
        r[0]^=bit(start+i);
        r[start+i]^=1;
    }
    return r;
}
U H(const Board& r){
    int n=r.size();uint32_t V=bit(n);
    std::vector<U> paths((size_t)V*n);
    for(int v=0;v<n;v++)paths[(size_t)bit(v)*n+v]=1;
    for(uint32_t S=1;S<V;++S){
        uint32_t bits=S;
        while(bits){
            int i=__builtin_ctz(bits);bits&=bits-1;
            U w=paths[(size_t)S*n+i];
            if(!w)continue;
            uint32_t next=r[i]&~S;
            while(next){
                int j=__builtin_ctz(next);next&=next-1;
                paths[(size_t)(S|bit(j))*n+j]+=w;
            }
        }
    }
    U h=0;for(int i=0;i<n;i++)h+=paths[(size_t)(V-1)*n+i];
    return h;
}
bool strong(const Board& r) {
    for(int v=0;v<(int)r.size();v++){
        uint32_t q=bit(v),seen=q;
        while(q){int u=__builtin_ctz(q);q&=q-1;q|=r[u]&~seen;seen|=r[u];}
        if(seen!=bit(r.size())-1)return false;
    }
    return true;
}
int main(){
    const Board a{6,16,2,39,45,7},b{48,17,51,23,32,10},c{24,21,17,6,8},d{2,44,17,53,3,21};
    auto check=[](Board x,int m,int k,U expected,bool strict=false){
        auto t=build(x,m,k);U h=H(t);
        assert(h==expected);
        if(strict)assert(strong(t));
        std::cout<<m<<":"<<k<<" -> "<<h<<"\n";
    };
    check(Ord(a,b),5,0,323); check(Ord(a,b),5,1,57667); check(Ord(a,b),5,4,229699); check(Ord(a,b),5,16,917827,true);
    check(Ord(c,d),6,7,205935); check(Ord(c,d),6,13,383029); check(Ord(c,d),6,15,440711); check(Ord(c,d),6,43,1264451,true);
    check(Ord(c,d),7,116,3428793,true); check(Ord(c,d),7,117,3443719,true);
    check(Ord(c,d),7,118,3480403,true); check(Ord(c,d),7,84,2483617,true);
}
