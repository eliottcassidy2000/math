#include <bits/stdc++.h>
using namespace std;using I=__int128_t;
I T(I x){return x*(x+1)*(x+2)/6;}
I G(I x){return x*(x+1)/2;}
string dec(I v){if(!v)return "0";string r;while(v){r+=char('0'+v%10);v/=10;}reverse(r.begin(),r.end());return r;}
template<class F>I last(F pred){I a=0,b=1;while(pred(b))b*=2;while(b-a>1){I x=(a+b)/2;if(pred(x))a=x;else b=x;}return a;}
I ind(I z){return last([&](I x){return T(x)<=z;});}
I lift(I L,I C){I a=last([&](I x){return G(x+1)-1<=L&&G(x)+C<=L;});cout<<"A="<<dec(a)<<" through "<<dec(T(a+1)-1)<<"\n";return T(a+1)-1;}
int main(int argc,char **argv){
 if(argc!=3)return 2;
 const I L=stoll(argv[2]),C=343867;ifstream in(argv[1]);string ln;getline(in,ln);getline(in,ln);
 if(ln!="t 64000000000 4 241 343867")return 2;
 vector<int>E;int x;while(in>>x)E.push_back(x);
 if(!in.eof()||E.size()!=241||E.front()!=17||E.back()!=C||
    adjacent_find(E.begin(),E.end(),greater_equal<int>())!=E.end())return 2;
 vector<bool>bad((int)C+1);for(int x:E)bad[x]=1;
 const int L0=10000;vector<bool> V(L0+1);V[0]=1;
 for(int j=1;j<=5;j++){auto W=V;for(int a=1;T(a)<=L0;a++)for(int n=T(a);n<=L0;n++)if(V[n-(int)T(a)])W[n]=1;V.swap(W);}
 if(count(V.begin(),V.end(),false))throw logic_error("small range not covered");
 long long test=0,maxstep=0;
 for(long long a=ind(L0+1);G(a)<=C;a++){
   for(int e:E){if(e>=G(a+1))break;if(T(a)+e<=L0)continue;test++;
     long long j=1;
     for(;j<=a;j++){I r=T(a)+e-T(a-j);
       if(r>L)throw logic_error("outside 4-seed");
       if(r>C||!bad[(int)r])break;
     }
     if(j>a)throw logic_error("all predecessors blocked");
     maxstep=max(maxstep,j);
   }
 }
 cout<<"checked "<<test<<" hole windows, maximum predecessor depth "<<maxstep<<"\n";
 I l5=lift(L,C),l6=lift(l5,0),l7=lift(l6,0);
 if(L==256000000000LL)cout<<"256-billion replay complete\n";
}
