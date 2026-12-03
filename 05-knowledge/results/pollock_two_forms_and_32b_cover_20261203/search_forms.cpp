
#include <bits/stdc++.h>
using namespace std;using V=array<int,4>;
int dot(V a,V b){int s=0;for(int i=0;i<4;i++)s+=a[i]*b[i];return s;}
int dt(V a,V b,V c,int i){int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;return a[j]*(b[k]*c[l]-b[l]*c[k])+a[k]*(b[l]*c[j]-b[j]*c[l])+a[l]*(b[j]*c[k]-b[k]*c[j]);}
V canon(V a){for(int&i:a)i=abs(i);sort(a.begin(),a.end());return a;}
long num(V k){int d=1;for(int i=0;i<4;){int j=i+1;while(j<4&&k[i]==k[j])j++;for(int l=2;l<=j-i;l++)d*=l;i=j;}return 24*(1<<(4-count(k.begin(),k.end(),0)))/d;}
int main(int argc,char**argv){
int lo=atoi(argv[1]),hi=atoi(argv[2]), t=sqrt(4*hi);vector<pair<int,V>>D,A;
for(int w=-t;w<=t;w++)for(int x=-t;x<=t;x++)for(int y=-t;y<=t;y++)for(int z=-t;z<=t;z++){
 if((w^x|w^y|w^z)&1)continue;
 V v{w,x,y,z};int n=dot(v,v)/4;
 if(n<lo||n>hi||n%2==0||n%5==0)continue;
 if(*find_if(v.begin(),v.end(),[](int u){return u;})<0)continue;
 D.push_back({n,v});if(canon(v)==v)A.push_back({n,v});
}
map<array<int,3>,set<V>>R;
for(auto [a,u]:A){vector<pair<int,V>>C;for(auto [b,v]:D)if(b>=a&&!dot(u,v))C.push_back({b,v});
 for(auto [b,v]:C){for(auto[c,w]:C){if(c<b||dot(v,w))continue;V r;for(int i=0;i<4;i++){int s=dt(u,v,w,i);assert(s%4==0);r[i]=s/4;}
 assert(dot(r,r)==4*a*b*c);
 if(r[0]%2){auto [w,x,y,z]=r;int f=(w-x-y-z)%4==0?1:-1;r={ (f*w-x-y-z)/2,(w+f*x+y-z)/2,(w-x+f*y+z)/2,(w+x-y+f*z)/2 };}
 assert(none_of(r.begin(),r.end(),[](int u){return u%2;}));for(int&i:r)i/=2;
 if(gcd(gcd(r[0],r[1]),gcd(r[2],r[3]))!=1)continue;
 R[{a,b,c}].insert(canon(r));
 }}
}
vector<tuple<double,array<int,3>,int,int>>res;
for(auto&[abc,rr]:R){
 int good=0;for(auto r:rr){assert(num(r)%8==0);good+=num(r)/8;}
 auto[a,b,c]=abc;int n=a*b*c,N=n;for(int p=2;p<=n;p++)if(n%p==0){N=N/p*(p+1);while(n%p==0)n/=p;}
 res.emplace_back(1.*good/N,abc,good,N);
}
sort(res.rbegin(),res.rend());for(int i=0;i<min<int>(50,res.size());i++){
 auto [d,abc,g,n]=res[i];auto[a,b,c]=abc;cout<<a<<","<<b<<","<<c<<" "<<g<<"/"<<n<<" "<<d<<"\n";
 for(auto r:R[abc]){for(auto x:r)cout<<x<<",";cout<<" ";}cout<<"\n";
}
}
