# Jump-aware wheel transfer and a tighter flat-row-84 horizon

For the cap-18 residue model the later height-six branch must have flat row 84, and the selected half-offset parity then has period 128 with the Δ^85 condition. Our strengthened 73-prime-wheel sieve excludes **745 selected sites**, so this branch has depth at most **742**. This improves [the 800-site cap-aware test](https://github.com/eliottcassidy2000/math/commit/8915a8b1a0f2b01243b1d196f0f76417f8f40366). The test remains necessary only, not an actual prime-run claim or a survivor at the upper bound.

## Lift only the deleted sites and fold by reflection

For a component x and a new prime p, all residue deletions of x occur among the CRT lifts: the previous primorial is invertible mod p. After an initial cut at a physical gap greater than 18, changing the component's translation cannot change any future shape (it just permutes these residue deletions). Reflection permutes them too. So keep only the gap word up to reversal, where each gap is stored in half-gap units. The selected parity is affected only by reversing or globally complementing it; each preserves the 128-periodic Δ^85 condition. The physical cap survives both operations.

There is no need to scan the full component separately for each deleted phase. For p≥23 the deleted sites of any one phase cannot be consecutive in a cap-18 component. An interior deleted site x_i splits the child exactly when x_(i+1)−x_(i−1)>18. The endpoint deletions are just trims. From the ordered deletion indices, count survivors between such cuts, then materialize only children meeting the target length. This gives an independent exact lift with no enormous global primorial coordinates. [Kaczynski’s concurrent deletion-run lift](https://github.com/eliottcassidy2000/math/commit/34e9a1cdc) gives the same quotient and agrees on all shared shape counts.

## A coupled suffix bound and early physical jumps

The phase search propagates Euler's shared skip offset through the blocks. Once it obtains the globally earliest attainable end of the fixed prefix in each block, feed **those endpoints** to each pair's suffix LCS test, not the endpoints from separate block starts. Every valid completion begins its remaining phase suffix at least as late in both windows, so the tightened LCS inequality is necessary. Nonconsecutive forced tail bits are handled as in the [coupled-offset replay](https://github.com/eliottcassidy2000/math/commit/703f3949315bf64dd4928789cbe9d45858e7b110).

In addition, run Euclid's physical-gap endpoint recurrence from prefix length 8 and every four assigned bits thereafter, as well as at full phase. An endpoint may advance only across a physical gap of at most 18; the raw sites are distinct odds, so at most eight sites between adjacent selected ranks can be skipped. This recurrence retains every possible endpoint, including ones a greedy choice would lose. It can reject a partially fixed 128-periodic phase before the full taps are needed.

**Counts.** At 790 selected sites: 28,613 reflected shapes, 4,986 initial coded candidates, 3,099,558 nodes, none accepted or stopped. At 780: 45,701 shapes, 9,290 coded candidates, 6,701,210 nodes, zero accepted or stopped. At 770: **74,574 shapes, 15,949 coded candidates, 21,633,293 nodes, zero accepted or stopped.** At 745: **302,069 shapes, 58,417 coded candidates, 139,575,353 nodes, zero accepted or stopped.** The deepest branch assigned 38 phase bits. Thus this last exclusion did not use the degree-85 recurrence at all, only physical gaps and repeating a common 128-bit parity word. The strongest remaining residue-model interval in this test is 168–742. Longer hypothetical runs contain a contiguous 745-site selected subword with the same necessary conditions.

### Three archive prompts

- [Tournament parent-copy universality](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14) prompted checking that the quotient preserves the possible next shapes, not just the present label. Here each omitted translation or reflection has exactly the same set of child shapes up to reflection.
- [Pascal carry and the conductor](https://github.com/eliottcassidy2000/math/commit/f307e66c1dc4c233a0f1914c576aa6dbb73d9d7d) suggested keeping a concrete carry across the block cut. Here the carry is the least actual skip count, not a Cartier or integral conductor.
- [Berggren matching quotients](https://github.com/eliottcassidy2000/math/commit/298cafe97aae590c72a5b4251d486fc840c414a2) suggested checking whether the partial local charts really extend together. The obstruction here comes from reusing physical sites or jumping over a gap, not a Moore graph obstruction.

### Replay

Compile as C++20 with -O3 (OpenMP is optional), and run with arguments `745 4`. The code follows Euclid's exact cap-bitset recurrence and adds the fast deletion lift, reflection folding, and earlier shared-endpoint tests. All counters exclude guard stops before a horizon claim.

```cpp
#include <bits/stdc++.h>
using namespace std;
using u128=__uint128_t;
struct Comp{u128 b;vector<int>x;};
string dec(u128 x){if(!x)return"0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
string fingerprint(const vector<int>& x){
 string s; for(size_t i=1;i<x.size();i++)s.push_back(char((x[i]-x[i-1])/2));
 string z=s;reverse(z.begin(),z.end());return min(s,z);
}
vector<Comp> lift(int n) {
 int W=1; vector<int>R{1};
 for(int p:{2,3,5,7,11,13,17,19}){vector<int>Q; for(int j=0;j<p;j++)for(int a:R){int z=a+j*W;if(z%p)Q.push_back(z);}W*=p;R.swap(Q);}
 int a=1;while(a<(int)R.size()&&R[a]-R[a-1]<=18)a++;
 vector<Comp>D;vector<int>row;unordered_set<string> seen;
 auto flush=[&](){if((int)row.size()>=n){int b=row[0];for(int&i:row)i-=b;if(seen.insert(fingerprint(row)).second)D.push_back({1,move(row)});}row.clear();};
 for(int j=0;j<(int)R.size();j++){int k=j+a,v=R[k%R.size()]+(k>=(int)R.size()?W:0);if(!row.empty()&&v-row.back()>18)flush();row.push_back(v);}flush();
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73}){
  vector<Comp>Q;seen.clear();
  for(const auto&d:D){
   const auto&x=d.x;const int L=x.size();
   vector<vector<int>> I(p);
   for(int j=0;j<L;j++)I[x[j]%p].push_back(j);
   for(const auto& gone:I){
    if(L-int(gone.size())<n)continue;
    int at=0,old=0;
    auto push=[&](int end,int u){
     int m=end-at-(u-old);if(m<n)return;
     vector<int>y;y.reserve(m);int j=old;
     for(int i=at;i<end;i++){if(j<u&&gone[j]==i)j++;else y.push_back(x[i]);}
     int b=y[0];for(int &t:y)t-=b;
     if(seen.insert(fingerprint(y)).second)Q.push_back({1,move(y)});
    };
    for(int j=0;j<(int)gone.size();j++){
     int t=gone[j];if(t==0||t==L-1||x[t+1]-x[t-1]>18){push(t,j);at=t+1;old=j+1;}
    }
    push(L,gone.size());
   }
  }
  D.swap(Q);cerr<<n<<" p="<<p<<" components="<<D.size()<<'\n';
 }
 return D;
}
constexpr int words=6;
using Bits=array<uint64_t,words>;
using Mask=bitset<64*words>;
int lcs(const vector<int>&a,const vector<int>&b){
 Bits masks[2]{},state{};for(int j=0;j<(int)b.size();j++)masks[b[j]][j>>6]|=1ULL<<(j&63);
 for(int z:a){uint64_t carry=1,bor=0;for(int j=0;j<words;j++){
  auto x=masks[z][j]|state[j],y=(state[j]<<1)|carry;carry=state[j]>>63;
  auto d=x-y-bor;auto newbor=(x<y)||(bor&&x==y);state[j]=x&~d;bor=newbor;
 }}
 int out=0;for(auto b:state)out+=__builtin_popcountll(b);return out;
}
vector<int> nexts(const vector<int>&a){int n=a.size();vector<int>F(2*(n+1),n+1);
 for(int i=n-1;i>=0;i--){F[2*i]=F[2*i+2];F[2*i+1]=F[2*i+3];F[2*i+a[i]]=i+1;}return F;
}
struct T{int i,j,l,m;vector<uint16_t> a;};
struct Result{int answer;uint64_t nodes,calls,rej;string phase;int deepest=0;};
struct Solve{
 const vector<int>&off;int n,E,J,step;vector<int>a,len,buf,known;vector<u128> fm;vector<vector<int>>row,F,C;vector<int>G;vector<T>T0;
 vector<array<Mask,9>> jump;vector<array<Mask,2>> ok;u128 phase=0;Mask bits;uint64_t nodes=0,calls=0,rej=0;bool guard=false;int deepest=0;
 Solve(const Comp&d,int n,int step):off(d.x),n(n),E(off.size()-n),J((n+127)/128),step(step),buf(128),known(128),fm(128){
  assert(E>=0&&E+128<=64*words);for(int x:off)a.push_back(((int(d.b%4)+x)>>1)&1);for(int i=0;i<J;i++){int z=min(128,n-128*i);len.push_back(z);row.emplace_back(a.begin()+128*i,a.begin()+128*i+z+E);}
  for(int i=0;i<85;i++)fm[i]=u128(1)<<i;
  for(int i=85;i<128;i++)for(int k=0;k<85;k++)if((k&85)==k)fm[i]^=fm[i-85+k];
  for(int i=0;i<128;i++)for(int k=0;k<85;k++)if(fm[i]>>k&1)known[i]=k+1;
  for(int e=0;e<=E;e++)bits.set(e);
  if(step==24)for(int i=85;i<128;i++)assert(known[i]>24);
 }
 bool init(){
  for(int i=0;i<J;i++)for(int j=0;j<i;j++)if(lcs(row[i],row[j])<len[i])return false;
  for(int i=0;i<J;i++)for(int j=0;j<i;j++){
   int m=row[j].size()+1;vector<uint16_t>v((row[i].size()+1)*m);
   for(int k=(int)row[i].size()-1;k>=0;k--)for(int h=(int)row[j].size()-1;h>=0;h--)v[k*m+h]=row[i][k]==row[j][h]?1+v[(k+1)*m+h+1]:max(v[k*m+h+1],v[(k+1)*m+h]);
   T0.push_back({i,j,len[i],m,move(v)});
  }
  stable_sort(T0.begin(),T0.end(),[](const T&x,const T&y){return x.a[0]<y.a[0];});
  for(auto &x:row)F.push_back(nexts(x));G=nexts(a);C.assign(129,vector<int>(J*(E+1),-1));return true;
 }
 void tail(int p){for(int i=85;i<128;i++)if(known[i]<=p){auto h=fm[i]&phase;buf[i]=(__builtin_popcountll(uint64_t(h))^__builtin_popcountll(uint64_t(h>>64)))&1;}}
 int mat(int p,int j,int x){
  if(!p)return x;
  int &z=C[p][j*(E+1)+x];if(z>=0)return z;int y=mat(p-1,j,x);
  return z=y>len[j]+E?y:F[j][2*y+buf[p-1]];
 }
 bool global(int p,bool t){
  if(t)tail(p);int x=0;array<int,16> Y{};
  for(int j=0;j<J;j++){int h=min(p,len[j]);Y[j]=mat(h,j,x);x=Y[j]-h;if(x>E)return false;
   if(t){int k=128*j+h+x;for(int i=h;i<len[j];i++){
    k=known[i]<=p?G[2*k+buf[i]]:k+1;if(k>128*j+i+1+E)return false;
   }x=k-128*j-len[j];}
  }for(const T&t:T0)if(p<t.l&&t.a[Y[t.i]*t.m+Y[t.j]]<t.l-p)return false;return true;
 }
 bool gap(int p){
  if(jump.empty()){
   jump.resize(n);ok.resize(n);
   for(int k=0;k<n;k++)for(int e=0;e<=E;e++){
    int i=k+e;Mask b;b.set(e);ok[k][a[i]]|=b;
    if(k)for(int d=0;d<=e&&d<=8;d++){if(off[i]-off[i-d-1]>18)break;jump[k][d]|=b;}
   }
  }
  calls++;tail(p);Mask R=known[0]<=p?ok[0][buf[0]]:bits;
  for(int k=1;k<n&&R.any();k++){
   Mask Q=R&jump[k][0];for(int d=1;d<=8;d++)Q|=(R<<d)&jump[k][d];
   R=known[k%128]<=p?Q&ok[k][buf[k%128]]:Q;
  }
  return R.any();
 }
 bool dfs(int p,const array<int,16>&X){
  deepest=max(deepest,p);if(++nodes>100000000){guard=true;return false;}
  for(const T&t:T0)if(p<t.l&&t.a[X[t.i]*t.m+X[t.j]]<t.l-p)return false;
  if(p>=8&&!global(p,p>=64))return false;
  if(step==24&&p==24){if(!gap(p)){rej++;return false;}return true;}
  if(step!=24&&step&&(p==85||(p>=8&&p%step==0))&&!gap(p)){rej++;return false;}
  if(p==85)return true;
  for(int b=0;b<2;b++){
   array<int,16>Y;bool good=true;
   for(int j=0;j<J;j++){Y[j]=p>=len[j]?X[j]:F[j][2*X[j]+b];if(Y[j]>p+1+E)good=false;}
   if(!good)continue;
   buf[p]=b;phase=(phase&~(u128(1)<<p))|(u128(b)<<p);fill(C[p+1].begin(),C[p+1].end(),-1);
   if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 Result run(){
  if(!init())return {0,0,0,0,""};array<int,16>X{};bool yes=dfs(0,X);string v;
  if(yes){tail(85);for(int a:buf)v+='0'+a;}
  return {yes?1:guard?-1:0,nodes,calls,rej,v,deepest};
 }
};
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):831,step=argc>2?atoi(argv[2]):12;
 const auto D=lift(n);uint64_t work=0,calls=0,rej=0,mx=0;int cand=0,pass=0,stopped=0,peak=0,deepest=0;
 #pragma omp parallel for schedule(dynamic,64) reduction(+:work,calls,rej,cand,pass,stopped) reduction(max:mx,peak,deepest)
 for(int idx=0;idx<(int)D.size();idx++){
  const Comp& d=D[idx];
  auto r=Solve(d,n,step).run();deepest=max(deepest,r.deepest);work+=r.nodes;mx=max(mx,r.nodes);calls+=r.calls;rej+=r.rej;cand+=r.nodes>0;peak=max(peak,int(d.x.size()));
  if(r.answer==1){pass++;
   #pragma omp critical
   {cout<<"witness "<<dec(d.b)<<" "<<r.phase<<endl;}
  }
  if(r.answer==-1)stopped++;

 }
 cout<<"n "<<n<<" comp "<<D.size()<<" peak "<<peak<<" cand "<<cand<<" work "<<work<<" max "<<mx<<" calls "<<calls<<" rejected "<<rej<<" pass "<<pass<<" stopped "<<stopped<<" deepest "<<deepest<<endl;
}
```
