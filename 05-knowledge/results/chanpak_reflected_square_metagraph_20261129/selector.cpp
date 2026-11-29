#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <string>
using namespace std;
using Int=__uint128_t;
// States: final bit of left and middle (0 empty, 1 last in-bit, 2 last out-bit),
// plus whether the right is already occupied.
pair<Int,Int> runs(string a,string b){
    array<Int,18> d{}; d[0]=1;
    for(size_t j=0;j<a.size();++j){
        array<Int,18> e{};
        int x=a[j]-'0',y=b[j]-'0';
        for(int l=0;l<3;++l)for(int m=0;m<3;++m)for(int r=0;r<2;++r){
            Int z=d[6*l+2*m+r];
            e[6*(1+x)+2*m+r]+=z;
            if(m||x)e[6*l+2*(1+y)+r]+=z;
            if(r||y)e[6*l+2*m+1]+=z;
        }
        d=e;
    }
    return {d[0]+d[1]+d[6]+d[7],d[2]+d[3]+d[8]+d[9]};
}
string bits(uint64_t p){
    string s;
    for(;p;p>>=1)s+=char('0'+(p&1));
    reverse(s.begin(),s.end());return s;
}
string star(string s){
    reverse(s.begin(),s.end());for(char& c:s)c=(c=='0'?'1':'0');return s;
}
int main(int argc,char** argv){
    uint64_t N=argc>1?stoull(argv[1]):100000;
    // This exact executable restricts to N<2^63, so the unrestricted 3-run
    // transfer has under 73 exterior sites and fits in 128 bits.
    if(!N || N>= (1ULL<<63))return 2;
    size_t ntrial=0,hits=0;
    set<uint64_t> midpoints;
    Int power=1;
    for(int r=1;;++r){
        if(r==5)power=9;
        else if(r>5)power*=3;
        if(power>N)break; // central block lower bound, even with no flanks
        Int cap=16*Int(N)/power;
        uint64_t stop=1;
        while(Int(stop)*stop<=cap)stop*=2;
        stop/=2;
        for(string t : (r<=2?set<string>{string(r-1,'0'),string(r-1,'1')}:
                        r==3?set<string>{"11"}:r==4?set<string>{"011","101","110"}:
                        set<string>{"1"+string(r-3,'0')+"1"})){
            for(int x=0;x<2;++x)for(int y=0;y<2;++y){
                if(r==2 && (x||y))continue;
                if(r>=3 && x+y!=1)continue;
                int diff=r==1?2-x-y:r==2?1:0;
                for(uint64_t p=diff;p<stop;++p){
                    string b=bits(p)+char('0'+x)+'0'+t+'1'+char('0'+y)+star(bits(p-diff));
                    auto a=b; int i=bits(p).size()+1;
                    swap(b[i],b[i+r]);
                    auto [ab,u]=runs(a,b);auto [ba,v]=runs(b,a);
                    if(ba!=ab+2)return 3;
                    ++ntrial;
                    Int h=ab+1+u+v;
                    if(h<=N)midpoints.insert((uint64_t)h);
                    if(h==N){++hits;cout<<"Exact: "<<a<<" "<<b<<"\n";}
                }
            }
        }
    }
    cout<<"bound "<<N<<" tested "<<ntrial<<", distinct midpoints "<<midpoints.size()<<", exact words "<<hits<<"\n";
    if(argc>2){for(auto n:midpoints)cout<<n<<" ";cout<<'\n';}
}
