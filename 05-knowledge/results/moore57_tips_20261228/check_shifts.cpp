// Exact bounds for additive rows in a single board. C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using I=long long;
using Row=array<I,6>;
using Family=vector<Row>;
int d,t,sigma;
Row a{};
I total,spread,canonical,survivors,least;
vector<pair<int,int>> trials;
Family examples;

// Lower bound for min sum |n|^2 h_n, with sum n h_n = 1 and h_n >= 0.
// Adding the identity at cost 10000 gives an initial feasible basis.
// All entries multiplied by the basis determinant. Bland pivot order.
I lower(Family v) {
    int n=int(v.size());
    for(int i=0;i<t;i++) {
        Row u{}; u[i]=1;
        v.push_back(u);
    }
    Family col=v;
    vector<I> cost(n+t),red(n+t);
    Row b{},basis{};
    I den=1;
    for(int j=0;j<n+t;j++) {
        cost[j]=j<n ? inner_product(v[j].begin(),v[j].end(),v[j].begin(),0LL) : 10000;
        red[j]=cost[j]-10000*accumulate(v[j].begin(),v[j].end(),0LL);
    }
    for(int i=0;i<t;i++) { b[i]=1; basis[i]=n+i; }
    for(;;) {
        int j=0;
        while(j<n+t && red[j]>=0) ++j;
        if(j==n+t) break;
        int r=-1;
        for(int i=0;i<t;i++) if(col[j][i]>0) {
            if(r<0) { r=i; continue; }
            I cmp=b[i]*col[j][r]-b[r]*col[j][i];
            if(cmp<0 || (cmp==0 && basis[i]<basis[r])) r=i;
        }
        assert(r>=0);
        Row pivot=col[j];
        I pc=red[j],nd=pivot[r];
        auto exact=[&](I x){ assert(x%den==0); return x/den; };
        for(int k=0;k<n+t;k++) {
            I y=col[k][r];
            for(int i=0;i<t;i++) if(i!=r)
                col[k][i]=exact(nd*col[k][i]-pivot[i]*y);
            red[k]=exact(nd*red[k]-pc*y);
        }
        for(int i=0;i<t;i++) if(i!=r) b[i]=exact(nd*b[i]-pivot[i]*b[r]);
        basis[r]=j;
        den=nd;
    }
    Row dual{};
    for(int i=0;i<t;i++) dual[i]=10000*den-red[n+i];
    // Independently certify each dual inequality on the original columns.
    for(int j=0;j<n;j++)
        assert(inner_product(v[j].begin(),v[j].end(),dual.begin(),0LL)<=cost[j]*den);
    I val=accumulate(dual.begin(),dual.end(),0LL);
    assert(val>=0);
    return 10000*val/den;
}
bool first_in_orbit() {
    for(int m=1;m<d;m++) if(gcd(m,d)==1) for(int i=0;i<t;i++) {
        Row u{};
        for(int j=0;j<t;j++) u[j]=(m*(a[j]+d-a[i]))%d;
        sort(u.begin(),u.begin()+t);
        if(u<a) return false;
    }
    return true;
}
bool scattered() {
    for(auto [m,bound]:trials) {
        Row u{}; I s=0,q=0;
        for(int i=0;i<t;i++) {
            u[i]=a[i]*m%d;
            s+=u[i]; q+=u[i]*u[i];
        }
        sort(u.begin(),u.begin()+t);
        for(int i=0;i<t;i++) {
            if((i==0 || u[i-1]!=u[i]) && 225*(t*q-s*s)<bound) return false;
            q+=d*(2*u[i]+d); s+=d;
        }
    }
    return true;
}
vector<I> costs(int size) {
    vector<Family> cases(d);
    Row h{};
    auto go=[&](auto self,int left,int j,int s)->void {
        if(!left) { cases[(s%d+d)%d].push_back(h); return; }
        for(int k=j;k<t;k++) {
            h[k]++;
            self(self,left-1,k,s+a[k]);
            h[k]--;
        }
    };
    go(go,size,0,-accumulate(a.begin(),a.end(),0LL));
    vector<I> out;
    for(auto &f:cases) out.push_back(lower(f));
    return out;
}
void check() {
    ++total;
    if(!scattered()) return;
    ++spread;
    if(!first_in_orbit()) return;
    ++canonical;
    vector<I> rigid=costs(t),internal=costs(t-1);
    bool any=false;
    for(int k=0;k<d;k++) {
        vector<int> have(d,56/d);
        have[0]--;
        for(int j=0;j<t;j++) --have[(a[j]+k)%d];
        if(have[0]<0) continue;
        I amount=(t-1)*internal[(d+k-sigma)%d];
        for(int i=0;i<d;i++) amount+=have[i]*rigid[(i+d-sigma)%d];
        I excess=amount-10000*(110*t-56);
        least=min(least,excess);
        if(excess<=0) any=true;
    }
    if(any) { survivors++; if(examples.size()<3) examples.push_back(a); }
}
void enumerate(int i) {
    if(i==t) { check(); return; }
    for(int j=int(a[i-1]);j<d;j++) {
        if(i>=56/d && a[i-56/d]==j) continue;
        a[i]=j;
        enumerate(i+1);
    }
}
void run(int modulus,int exceptions) {
    d=modulus; t=exceptions;
    a={}; trials.clear(); examples.clear();
    sigma=(55*56/2)%d;
    total=spread=canonical=survivors=0; least=1LL<<60;
    for(int m=1;m<=d/2;m++) {
        int sum=0,hi=0;
        for(int j=0;j<56;j++) {
            int r=m*j%d;
            sum+=r*(d-r); hi=max(hi,r*(d-r));
        }
        trials.push_back({m,4*t*(sum-(t+1)*hi)});
    }
    enumerate(1);
    cout<<"d "<<d<<" t "<<t<<" multiset "<<total<<" spread "<<spread
        <<" orbits "<<canonical<<" remain "<<survivors;
    if(least<(1LL<<60)) cout<<" least gap x10000 "<<least;
    cout<<endl;
    for(auto x:examples) {
        cout<<"  representative";
        for(int i=0;i<t;i++) cout<<" "<<x[i];
        cout<<endl;
    }
}
int main() {
    run(7,4); run(8,4); run(14,4);
    run(8,5); run(14,5); run(28,5);
    run(28,6); run(56,6);
}
