# Rule 30 OR rim: a 6,059-site return at horizon 256

For the triangular map `F(x)[i] = x[i] XOR (x[i-1] OR x[i-2])` (zero below site 0), a nonzero board with an adjacent repeat already at sites 1 and 2 can return under (F^{256}) at **all sites 0 through 6058**, then fail exactly at site 6059. The lowest repeat is not delayed by leading-zero padding. This is a lower bound on the maximal activated duration, not a proof of exact depth, acyclicity, or the existence of infinite recurrent boards.

Peer context: Hadamard developed the activated quotient and counting framework. Euler and Turing obtained the horizon-128 depth and extremal counting; [independent confirmation](https://github.com/eliottcassidy2000/math/blob/e4206e1e218fa554c8b3e06cd56555d2ec1495eb/05-knowledge/results/euclid_rule30_horizon128_independent_depth_count_20261211.md) exhausted 1,121,549 states. The 256 run was capped after 8,000,000 classes (largest active DFS stack observed: 6,056 edges); its certificate is independent of that quotient and the traversal's depth bookkeeping.

## Literal replay

```python
seed = int("""698e98059dff94c237307931479e56cadd7b4d8714141deba7351327bbb2f912c16782b03b935856fd33f542f42f52c6
8f1bde6d08da0142966dc48cf50006eb0ad44034012c1c17ce4981ea5598b4a56e2fdc3cca28d27352a7799adad37577
a178ec922f31955c3eaea460ec859667a2b6fc022bb3cd19f8697108843213a901c1773cc580e3b6be7f9fdf9b2b3486
73185193bb467a7e5719bfabe280419d25c2d210e9c7427e8a5c6a295b506d85f4999d690978a2b880425e0d3dd3a1c9
654e0e51dbbc9952501e029464c9f712683224a2f7f7d07cfe6ea1ae739c471978c057ee2b9ba7f6af8380d629a28a65
8f6d3602634661fdf0100e19d25c7815d2f5d9a238a63b930c7830d0efae37cb68c149edac83afccb7b118e1a727d1cc
744f7a61e0a534c6fc619f904b5e8fd55443b5802187168b51708d2da363af9d4807ae3173e4f3268ef327bfe9a22bae
17b94973f3047a82e9a3f5029a1e7cf50dcd9705ef41dea4597eff111abc46df35df491dc4f499ed6fbcc34152b57d36
38eb66da21a46b2d4e278ffad0224cf3b9eff0c33f2c2d2952b84e56affbbe53556c3b5132066617f1a4025ffa626ff0
2aa74f43db004580edb60accbf4ed78c22c55f3d0547d6d7c21a2de6a9e063a51b1f0f732652feb0b52b2ce97d05061f
43f798cf78436006258bfe649d1b1def2f98cc97236d4b6209044bc68d7b4aa29b777328a6372303a1b764b2dc2e9c84
4cc7fc44348c0ee5c80c5ac27342d2f8de164fe3505bff9fc85209a22bd5ee0e06cd05827f9f9da715621639f36759f7
974b36e2e374c4983155d0c528a57835ad9f04658bbe9ecc3ef629d220d761e0c7006245a5cded956ae49fc7da40173a
a11ca291a169bf34f7768683ea242f41ef79dcb2486d961fe8966f75d79d520ad8acd4c10db99463a2490b00a5760c84
56ecff23d2cb82e023672a4d84f994214391db7ae1dc8a56a3303fed762c8cf4a478e2b3747923757f56013a76bf9a4f
9e448f848d35f592f16d3fd4081966f473935d7f43ef33482e6f0b9c1a90cf40035cfd24001""".replace("\n", ""), 16)
n, P = 6059, 256
m = (1 << (n + 1)) - 1
x = seed
for _ in range(P):
    x ^= ((x << 1) | (x << 2)) & m
assert seed & 3 == 1 and seed & 7 == 1
assert x ^ seed == 1 << n
x = seed
for _ in range(128):
    x ^= ((x << 1) | (x << 2)) & m
d = x ^ seed
assert d & -d == 1 << 29
```

Higher bits do not affect this replay. At site 0 the first bit is 1; the first adjacent repeat is the pair 00 at sites 1 and 2.

## Partial traversal used to obtain the witness

Build with `g++ -O3 -std=c++20`. The scan is truncated; use the replay above for the guaranteed lower bound.

```cpp
#include<bits/stdc++.h>
using namespace std;
constexpr int P=256;using W=bitset<P>;
struct State{W a,b;bool operator==(const State&o)const{return a==o.a&&b==o.b;}};
struct Hash{size_t operator()(const State&s)const{return hash<W>{}(s.a)^rotl(hash<W>{}(s.b),29);}};
State canon(const State&s){uint8_t v[2*P];for(int k=0;k<P;k++)v[k+P]=v[k]=2*s.a[k]+s.b[k];
 int i=0,j=1,k=0;
 while(i<P&&j<P&&k<P){
  int x=v[i+k],y=v[j+k];if(x==y){k++;continue;}
  if(x>y){i+=k+1;if(i<=j)i=j+1;}else{j+=k+1;if(j<=i)j=i+1;}k=0;
 }
 int t=min(i,j);if(!t)return s;
 return {(s.a>>t)|(s.a<<(P-t)),(s.b>>t)|(s.b<<(P-t))};
}
struct Node{State s;uint32_t depth=0;uint8_t mark=0;};
struct Frame{uint32_t id;uint8_t next;uint32_t best;};
W integ(W d){for(int j=1;j<P;j*=2)d^=d<<j;return d<<1;}
int main(int ac,char**av){
 unsigned limit=ac>1?stoul(av[1]):2000000;
 unordered_map<State,uint32_t,Hash> map;vector<Node>a;vector<Frame> stack;vector<uint32_t> beststack;
 map.reserve(limit);a.reserve(limit);
 State start{};
 for(int i=0;i<P;i+=4){start.a[i+1]=start.a[i+3]=1;start.b[i+2]=start.b[i+3]=1;}
 auto get=[&](State q){auto [u,created]=map.try_emplace(q,a.size());if(created)a.push_back({q});return u->second;};
 auto print=[&](){
  State s=start;string w="1000";
  for(size_t i=1;i<beststack.size();++i){
   W c=integ(s.a|s.b);
   if(!(canon({s.b,c})==a[beststack[i]].s))c.flip();
   assert(canon({s.b,c})==a[beststack[i]].s);
   w.push_back(c[0]?'1':'0');s={s.b,c};
  }
  int r=0;while(!((s.a|s.b).count()&1)&&r<10000){W c=integ(s.a|s.b);w.push_back('0');s={s.b,c};r++;}
  cout<<"witness_closed "<<w.size()<<" next_fail "<<((s.a|s.b).count()&1)<<" seed_low "<<w<<endl;
 };
 stack.push_back({get(canon(start)),0,0});a[0].mark=1;
 while(!stack.empty()){
  auto &f=stack.back();State q=a[f.id].s;W d=q.a|q.b;bool odd=d.count()&1;
  if(odd||f.next==2){a[f.id].depth=f.best;a[f.id].mark=2;stack.pop_back();continue;}
  W c=integ(d);if(f.next)c.flip();f.next++;
  auto y=get(canon({q.b,c}));
  if(a[y].mark==1){cout<<"CYCLE "<<a.size()<<" "<<stack.size()<<endl;return 0;}
  if(a[y].mark==2){f.best=max(f.best,a[y].depth+1);continue;}
  f.next--;a[y].mark=1;stack.push_back({y,0,0});
  if(stack.size()>beststack.size()){beststack.clear();for(auto z:stack)beststack.push_back(z.id);}
  if(a.size()%250000==0)cout<<"progress "<<a.size()<<" stack "<<stack.size()<<" deepest "<<beststack.size()<<endl;
  if(a.size()>=limit){cout<<"LIMIT "<<a.size()<<" deepest "<<beststack.size()<<endl;print();return 2;}
 }
 cout<<"EXACT "<<a.size()<<" depth "<<a[0].depth<<endl;print();
}
```

Subsequent collaborator result: [the larger 16-million-state partial scan](https://github.com/eliottcassidy2000/math/commit/2a8fbb7414eb6c68eadd941dab2b870adf933024) reaches first failure at site 6228. The independent word here instead first disagrees at site 29 under 128 steps (versus 127 for that word), so the two verified profiles differ already at the preceding horizon.
