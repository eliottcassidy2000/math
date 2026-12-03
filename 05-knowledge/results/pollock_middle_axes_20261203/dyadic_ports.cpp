// Sieve every exponent in the finite analytic gap with a six-equal-center chart.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <vector>
#include <stdexcept>

using I = std::int64_t;
using Big = __int128_t;
constexpr int depth = 12;
constexpr int mask = (1<<depth)-1;
constexpr int wide = (1<<(depth+2))-1;
constexpr I scale = 256;
constexpr Big denom = Big(scale)*scale*scale;
Big cube(Big x) { return x*x*x; }

int posmod(I x,int q) { int r=x%q; return r<0 ? r+q : r; }
int inverse(int x,int q) {
    if (q==1) return 0;
    for(int j=1;j<q;++j) if(I(x)*j%q == 1) return j;
    throw std::logic_error(std::to_string(x)+" is not a unit modulo "+std::to_string(q));
}
struct Root {
    std::vector<unsigned char> bytes;
    int bits(int i) const {
        const int j=i/8;
        return (bytes.at(j) | (bytes.at(j+1)<<8) | (bytes.at(j+2)<<16))>>(i%8);
    }
};

bool admissible(int v,int a,int q,int invq,int derivative,const Root& root,Big height) {
    // u/2^a lies between these endpoints divided by scale.
    I low = scale*v + (root.bits(a-8)&255);
    Big base=12*cube(q)*denom;
    if (height - base - 2*cube(low+1)<denom ||
        2*base + 2*cube(low) - height<denom) return false;

    int h = v-(root.bits(a)&wide);
    int residue = posmod(-I(derivative)*h-2*q,wide+1);
    if(residue%4) throw std::logic_error("port missed the congruence modulo four");
    int m=(residue/4*invq)&mask, bits=depth;
    while(bits>=3 && m%4==0) { m/=4;bits-=2; }
    return bits>=3 && m%8!=7;
}

int main(int argc,char**argv) {
    if(argc!=5 && argc!=6)return 2;
    int c=std::stoi(argv[1]), last=std::stoi(argv[2]), maxq=std::stoi(argv[3]);
    if ((c!=1&&c!=7)||last<120||last>1500000||maxq<1||maxq>20000) return 2;
    std::ifstream input(argv[4],std::ios::binary);
    Root root{{std::istreambuf_iterator<char>(input),std::istreambuf_iterator<char>()}};
    std::ofstream samples;
    if(argc==6) { samples.open(argv[5]); if(!samples)return 2; }
    int z=root.bits(0)&wide;
    int derivative=posmod(((6LL*z*z+1)%(wide+1))*inverse(3,wide+1),wide+1);
    const int first=120;
    std::vector<bool> done(last+1);
    int remaining=last-first+1, used=0;
    for(int q=1;q<=maxq && remaining;q+=2) {
        if(q%3==0)continue;
        int inv2=inverse(2,q),inv4=inverse(4,q),invq=inverse(q,1<<depth);
        std::vector<std::vector<int>> roots(q);
        for(I u=0;u<q;++u)roots[((2*u*u*u+u)/3)%q].push_back(u);
        struct Lane {int shift,power; Big height;};
        std::vector<Lane> lanes;
        for(int r=1;r<=50;++r) {
            I power=I(1)<<r;
            if(c*Big(power)>4*cube(q) && c*Big(power)<10*cube(q))
                lanes.push_back({r,int(power%q),3*c*Big(power)*denom});
        }
        if(lanes.empty())continue;
        int bottom=0, p=1%q, ip=p;
        for(int a=0;3*a<=last;++a) {
            int slice=root.bits(a);
            if(a>=20) for(const auto& lane:lanes) {
                const int k=3*a+lane.shift;
                if(k<first||k>last||done[k])continue;
                int target=c*((((I(p)*p%q)*p%q)*lane.power)%q+1)%q;
                int v0=(slice&3)^2;
                for(int y:roots[target]) {
                    int t=posmod(I(inv4)*posmod(I(y)*ip-bottom-v0,q),q);
                    if(admissible(v0+4*t,a,q,invq,derivative,root,lane.height)) {
                        done[k]=true; --remaining;used=q;
                        if(samples.is_open() && (k<151 || k%32768==111 || (k&(k-1))==0 || k==last))
                            samples<<k<<" "<<a<<" "<<q<<" "<<v0+4*t<<"\n";
                        break;
                    }
                }
            }
            // bottom=(r_c mod 2^a)/2^a in Z/qZ, accumulated one bit at a time.
            bottom=(I(bottom+(slice&1))*inv2)%q;
            p=2*p%q; ip=I(ip)*inv2%q;
        }
    }
    std::cout<<"c="<<c<<" exponents "<<first<<".."<<last<<" missing "<<remaining
             <<" last useful q "<<used<<"\n";
    if(remaining) {
        int shown=0;
        for(int k=first;k<=last && shown<35;k++)if(!done[k]){std::cout<<k<<" ";++shown;}
        std::cout<<"\n";
    }
    return remaining!=0;
}
