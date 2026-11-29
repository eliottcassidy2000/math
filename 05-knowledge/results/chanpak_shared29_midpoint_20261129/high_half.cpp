// All low chronological bits remain free; the fixed high half has bounded runs.
// Compile: c++ -std=c++17 -O3 high_half.cpp -o /tmp/chanpak-half
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>

using I = __int128_t;
using U = std::uint64_t;
constexpr int G=59, initial_h=162, initial_e=23, initial_u=299;

std::string decimal(I n) {
    if (n<0) return "-"+decimal(-n);
    std::string s;
    do {s.push_back(char('0'+n%10)); n/=10;} while (n);
    std::reverse(s.begin(),s.end());
    return s;
}

U reverse_width(U x, int width) {
    if(!width) return 0;
    x=((x&0x5555555555555555ULL)<<1)|((x>>1)&0x5555555555555555ULL);
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    return __builtin_bswap64(x)>>(64-width);
}

struct Chunk { int rev, loss; };
std::array<Chunk,65536> table;

void init_chunks() {
    for(int b=0;b<65536;++b) {
        int h=0,u=0,e=0;
        for(int j=0;j<16;++j) {
            int bit=(b>>j)&1;
            if(bit) h+=u-e;
            u=2*u-bit;
            e=bit;
        }
        table[b]={-u,-h};
    }
}

I evaluate(I x) {
    I h=initial_h, u=initial_u;
    int e=initial_e;
    while(x) {
        int b=int(x&65535);
        const Chunk c=table[b];
        h+=b*u-(b&1)*e-G*c.loss;
        x>>=16;
        if(x) {u=(u<<16)-G*c.rev; e=G*(b>>15);}
    }
    return h;
}

struct Scan {
    I target, best, best_x=0, best_signed=0;
    int n, lower_bits, upper_bits;
    int exact_hits=0;
    U prefixes=0, windows=0, proposed=0;
    explicit Scan(I t,I tolerance,int width):
        target(t),best(tolerance),n(width),lower_bits(n/2),upper_bits(n-lower_bits) {}

    void fixed(U v) {
        ++prefixes;
        const I s=I(1)<<lower_bits;
        const I d=target-initial_h;
        // Lower and upper bounds for z=reverse_low(y), x=s*v+y.
        // Truncating either integer division introduces <2 units after padding.
        I lo=(initial_u*s-(d+initial_e+best)/v)/G-3;
        I hi=(initial_u*s-(d-best)/(v+1))/G+3+3*((n+1)/2)/(4*v);
        lo=std::max<I>(lo,0); hi=std::min<I>(hi,s-1);
        if(lo>hi) return;
        ++windows;
        for(U z=U(lo);z<=U(hi);++z) {
            ++proposed;
            U y=reverse_width(z,lower_bits);
            I x=s*v+y, error=evaluate(x)-target;
            I abs=error<0?-error:error;
            if(abs==0) ++exact_hits;
            if(abs<=best) {best=abs;best_x=x;best_signed=error;}
        }
    }

    void farey(int bound) {
        // Consecutive fractions of the Farey sequence, starting at 1/2.
        int a=1,b=2,d=bound%2?bound:bound-1,c=(d+1)/2;
        const I scale=I(1)<<upper_bits;
        while(a<b) {
            fixed(U(scale*a/b));
            int k=(bound+b)/d;
            int p=k*c-a, q=k*d-b;
            a=c; b=d; c=p; d=q;
        }
    }

    // An upper half has leading digit one. Place its run changes from the MSB.
    void words(U prefix,int left,bool bit,int changes) {
        U tail=(U(1)<<left)-1;
        fixed((prefix<<left)|(bit?tail:0));
        if(!changes) return;
        for(int len=1;len<left;++len) {
            prefix=(prefix<<1)|bit;
            words(prefix,left-len,!bit,changes-1);
        }
    }
};

void control() {
    // For small widths, inspect all exact errors with independent direct states.
    for(int n=3;n<=12;++n) {
        U s=U(1)<<(n/2);
        for(U x=U(1)<<(n-1);x<(U(1)<<n);++x) {
            int h=initial_h,e=initial_e,u=initial_u;
            for(U tmp=x;tmp;tmp>>=1) {
                bool bit=tmp&1;
                if(bit) h+=u-e;
                e=bit?G:0;u=2*u-e;
            }
            assert(h==evaluate(x));
            Scan test(h,0,n);
            test.fixed(x/s);
            assert(test.exact_hits);
        }
    }
}

int main(int argc,char** argv) {
    int parameter=argc>1?std::atoi(argv[1]):7;
    std::string mode=argc>2?argv[2]:"runs";
    init_chunks(); control();
    auto run=[&](Scan& scan){
        if(mode=="farey") scan.farey(parameter);
        else if(mode=="full") {
            U bound=U(1)<<scan.upper_bits;
            for(U v=bound/2;v<bound;++v) scan.fixed(v);
        } else scan.words(0,scan.upper_bits,true,parameter-1);
        std::cout<<"width "<<scan.n<<" prefixes "<<scan.prefixes<<" windows "<<scan.windows
                 <<" addresses "<<scan.proposed<<" exact "<<scan.exact_hits
                 <<" nearest "<<decimal(scan.best_x)<<" error "<<decimal(scan.best_signed)<<std::endl;
    };
    if(mode=="full") {
        if(parameter<5 || parameter>31) return 2;
        I E=(I(1)<<(parameter-1))*((I(1)<<parameter)-1);
        I B=std::min<I>(65536,E/4);
        I lo=std::max<I>(1,(E-B-initial_h+initial_u-1)/initial_u);
        I hi=(E+B-initial_h)/(initial_u-G);
        for(int n=1;(I(1)<<(n-1))<=hi;++n) {
            if((I(1)<<n)-1<lo) continue;
            Scan scan(E,B,n);run(scan);
        }
    } else {
        if(parameter<1 || (mode=="farey" ? (parameter<2||parameter>1000000)
                             : (mode!="runs"||parameter>57))) return 2;
        const I E=(I(1)<<60)*((I(1)<<61)-1);
        for(int n:{113,114}) {Scan scan(E,I(1)<<56,n);run(scan);}
    }
}
