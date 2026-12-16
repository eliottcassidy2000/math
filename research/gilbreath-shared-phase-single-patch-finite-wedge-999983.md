# One extra shared-phase cone certifies the finite wedge through 999,983

Combine the [exact five-input and dyadic ceiling envelope](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) with [positive initial boxes](https://github.com/eliottcassidy2000/math/blob/5312db836cbd63b5f5afff4df642e2f0c3b28969/research/littlewood-gilbreath-positive-gap-mod3-parity-box-seed.md) and [shared prime residue phases](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md).

Apply a shared mod-3 and mod-5 exact positive-box check at every initial cone through **depth four**, plus just **one** initial cone at column 39 and depth six. All later checks use only parity caps, not true folded values. On all 78,496 consecutive odd-prime half-gaps through 999,983, this certifies the entire finite wedge i<3t. The upper array is wholly binary by depth 1824. The same rule on the smaller prefix through 199,999 is wholly binary by depth 674 and also certifies its entire wedge. This is not a record for direct prime verification or a uniform prime-gap bound.

## What the shared phases buy

Each modular phase is a *single* possible first-prime residue for the entire cone. At offset 2·(sum of preceding half-gaps), discard those initial residues that make the current label zero mod p. At the known exceptional prime p itself (3 or 5) instead require zero in that field. Because 3 and 5 are coprime, nonempty terminal masks in both fields imply compatible initial phase for that **same** candidate tape. The true top tape is among the retained candidates. The maximum apex over positive capped tapes and the two phase masks is a sound bound. All subsequent ordinary box optimizations remain upper bounds.

At 199,999, the five-input and ceiling envelope alone leaves 1,309,463 undecided wedge cells. Using positivity and mod 3 only at the first fold leaves 3,274. Enforcing positive boxes at every top cone through age four leaves 49. Keeping a common mod-3 phase leaves one. Adding mod 5 at those same ages does not remove that final cell; it remains at column 38, depth 14, also at 999,983. The extra cone at column 39, depth 6 with top caps (1,5,1,2,1,6,6) has certified apex at most 1, and is the only extra arithmetic cone used in the published verification. Independently, a single patch at (40,6) also suffices in the local dependency cone; no single age-five patch does in that dependency cone.

A minimal illustrative comparison of two shared-state losses: caps (1,2,1,6,4) give apex bound 3 if each adjacent pair gets its own mod-3 phase, versus 1 if the phase is shared. For caps (1,2,1,2,6), adding mod 5 to the shared mod-3 test similarly lowers 3 to 1. These examples concern abstract boxes, not claims that the maximizing tapes consist of consecutive prime gaps.

This is the reciprocal use of the [small-prime common-exponent Collatz veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md). In that direction square tests on different primes must use the same projection of the Pell exponent. Here the two modular tests must use the same gap tape and each test fixes its start for the whole cone. The [crown joint-shore test](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md) and [Moore leakage test](https://github.com/eliottcassidy2000/math/blob/39265a1f19785dcbf134b04a4ce88691aa7af1ac/research/fermat-moore57-four-shore-odd-carry-sylvester-veto.md) keep analogous shared intersection and rectangle data. No finite comparison alone gives the requested infinite estimates.

## Replay

Compile with `g++ -O3 -std=c++17` and run with argument 200000 or 1000000. Outputs are the top tape size, last prime and named cone cap, then the mode, number of undecided wedge cells, first false wall (−1 if none), and the cold depth. Once every cap is binary, all future absolute differences remain binary, so the replay need not continue further. The algorithm does not calculate a true folded row at any point.

```cpp
#include <bits/stdc++.h>
using namespace std;
int two(int X,int Y,int Z){
 int l[3]={X&1,Y&1,Z&1},u[3]={X,Y,Z},m=0;
 for(int j:{0,2}){
  int k=2-j;
  auto eval=[&](int y){int d=y<l[k]?l[k]-y:y>u[k]?y-u[k]:(y-l[k])&1;
    m=max(m,max(abs(l[j]-y),abs(u[j]-y))-d);};
  eval(l[1]);eval(Y);
  for(int z:{l[k],u[k]})for(int delta:{-1,1})eval(clamp(z+delta*((z-l[1])&1),l[1],Y));
 }
 return m;
}
int project(int x,int y){return max(x-(y&1),y-(x&1));}

int hb; unordered_map<unsigned long long,int> memo3;
int near(int x,int a,int b){return x<a?a-x:x>b?x-b:(x-a)&1;}
int far(int x,int a,int b){return max(abs(x-a),abs(x-b));}
int three(int a,int b,int c,int d){
 if(make_pair(a,b)>make_pair(d,c)){swap(a,d);swap(b,c);}
 unsigned long long key=(((unsigned long long)a*hb+b)*hb+c)*hb+d;
 auto j=memo3.find(key);if(j!=memo3.end())return j->second;
 int best=0;
 for(int y=b&1;y<=b;y+=2)for(int z=c&1;z<=c;z+=2){
  int u=abs(y-z), am=near(y,a&1,a), aM=far(y,a&1,a),
      dm=near(z,d&1,d), dM=far(z,d&1,d);
  best=max({best,far(u,am,aM)-near(u,dm,dM),far(u,dm,dM)-near(u,am,aM)});
 }
 memo3[key]=best;return best;
}


unordered_map<unsigned long long,int> memo4;
int four(int a,int b,int c,int d,int e){
 if(make_pair(a,b)>make_pair(e,d)){swap(a,e);swap(b,d);}
 unsigned long long key=((((unsigned long long)a*hb+b)*hb+c)*hb+d)*hb+e;
 auto got=memo4.find(key);if(got!=memo4.end())return got->second;
 int best=0;
 for(int y=b&1;y<=b;y+=2)for(int z=c&1;z<=c;z+=2)for(int t=d&1;t<=d;t+=2){
   int p=abs(y-z),q=abs(z-t),w=abs(p-q);
   int a0=near(y,a&1,a),a1=far(y,a&1,a),e0=near(t,e&1,e),e1=far(t,e&1,e);
   int l=near(p,a0,a1),L=far(p,a0,a1),r=near(q,e0,e1),R=far(q,e0,e1);
   best=max({best,far(w,l,L)-near(w,r,R),far(w,r,R)-near(w,l,L)});
 }
 memo4[key]=best;return best;
}

unordered_map<unsigned long long,int> seedcache;
int signed_filter(int mask,int p,int k,bool atprime){
 const int b=1<<((p-k%p)%p);return mask&(atprime?b:~b);
}
int seed(const int* U,int n,int i,int mode){
 unsigned long long key=1000*n+10*min(i,2)+mode;
 for(int j=0;j<n;j++)key=key*hb+U[j];
 auto it=seedcache.find(key);
 if(it!=seedcache.end())return it->second;
 int r=-1,g[9];
 auto visit=[&](auto&& self,int k,int off,int m3,int m5)->void{
  if(mode>=2)m3=signed_filter(m3,3,off,i+k==0);
  if(mode>=3)m5=signed_filter(m5,5,off,i+k==1);
  if(!m3||!m5)return;
  if(k==n){
   int v[9];copy(g,g+n,v);
   for(int h=n;h>1;h--)for(int j=0;j<h-1;j++)v[j]=abs(v[j+1]-v[j]);
   r=max(r,v[0]);return;
  }
  for(int a=2-(U[k]&1);a<=U[k];a+=2){g[k]=a;self(self,k+1,off+2*a,m3,m5);}
 };
 visit(visit,0,0,7,31);assert(r>=0);
 return seedcache[key]=r;
}
void run(const vector<int>&g,int mode){
 int N=g.size(),K=33;vector<vector<int>> S(K,g);
 long long W=0;int wall=-1,cold=-1;
 for(int t=1;t<N;t++){
  int k=t%K,p1=(t+K-1)%K,p2=(t+K-2)%K,p3=(t+K-3)%K,p4=(t+K-4)%K,mx=0;
  for(int i=0;i<N-t;i++){
   int z=project(S[p1][i],S[p1][i+1]);
   if(t>=2&&z>1)z=min(z,two(S[p2][i],S[p2][i+1],S[p2][i+2]));
   if(t>=3&&z>1)z=min(z,three(S[p3][i],S[p3][i+1],S[p3][i+2],S[p3][i+3]));
   if(t>=4&&z>1)z=min(z,four(S[p4][i],S[p4][i+1],S[p4][i+2],S[p4][i+3],S[p4][i+4]));
   if(mode&&(t<=4||(t==6&&i==39))&&z>1&&(mode!=4||t==1))z=min(z,seed(g.data()+i,t+1,i,mode==4?2:mode));
   for(int age:{4,8,16,32})if(t>=age&&z>1){
    const auto& Q=S[(t-age+K)%K]; int h=0;bool bad=false;
    for(int j=i;j<=i+age;j++){
      int a=Q[j];h=max(h,a);if((a&1)&&(!(z&1)||a<z))bad=true;if(h>z)break;
    }
    if(h<=z&&(bad||(!(z&1)&&Q[i]<z&&Q[i+age]<z)))z-=2;
   }
   S[k][i]=z;mx=max(mx,z);if(z>1&&i<3*t){W++;cerr<<"hot "<<i<<" "<<t<<" "<<z<<"\n";}if(i==0&&z>1&&wall<0)wall=t;
  }
  if(mx<=1){cold=t;break;}
 }
 cout<<mode<<" "<<W<<" "<<wall<<" "<<cold<<" "<<seedcache.size()<<"\n";
}
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):100000;vector<bool>comp(n);
 for(int i=2;i*i<n;i++)if(!comp[i])for(int j=i*i;j<n;j+=i)comp[j]=true;
 vector<int>g;int last=3;for(int x=5;x<n;x+=2)if(!comp[x]){g.push_back((x-last)/2);last=x;}
 hb=1+*max_element(g.begin(),g.end());cout<<g.size()<<" "<<last<<" "<<seed(g.data()+39,7,39,3)<<"\n";
 run(g,3);
}

```
