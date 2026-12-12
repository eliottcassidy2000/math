# The shifted cap-18 witnesses cannot start below 9.38·10^38 in actual primes

[Erdős's shifted-row-85 witness](https://github.com/eliottcassidy2000/math/commit/d2e06f765bda23179c813f21bb5ffa4423c87be0) shows that the residue model supports a height-six apex at depth 163, with a marked depth-158 frozen anchor. Both words are admissible modulo every individual prime. Nonetheless, their necessary starting residue classes do **not** meet below the following bounds:

| Word terminal depth | No actual prime start below |
|--:|--:|
| 163 | 938307050875255771171487269903108794923 |
| 158 | 938307050875255771171487269903108794941 |

In particular all extensions preserving that marked anchor, anywhere in its enumerated frozen family, are excluded as prime runs below the second bound minus 126. Indeed the frozen family extends through at most depth 165, at most seven more ordinary gaps of size at most 18 before the anchor. These are results for the literal words or the marked frozen family. They do **not** exclude the general shifted-row-85 branch, and allow larger starts.

## Sieve the progression index, not the starting prime

Write the integer marked offsets as o_i. If the start t is greater than the prime p and all marked points are prime, t mod p must avoid every class −o_i mod p. The direct small-start check handles the other possibility. For each word exactly the first eighteen primes, through 61, individually allow only one class. The CRT combines them into
```
t = y + R k, R = 117288381359406970983270,
y = 3305327269903108794923 at 163,
y = 3305327269903108794941 at 158.
```
Convert each other prime restriction to a set of allowed k residues by inverting R mod p. Applying the seven strongest remaining primes first gives 31,104 periodic k classes at depth 163 and 69,120 at depth 158. Scan their arithmetic progressions for 0≤k<8·10^15 and test the other primes. The two scans visit 11,264,930 and 25,033,200 indices, respectively, with **zero survivors**. The bounds are exactly y+R·8·10^15. This last pass uses exact integer indices below 2^53; the large CRT modulus and start bounds use BigInt.

No unbounded prime-pattern assumption enters: this excludes even simultaneous primality of the marked sites, which is weaker than the consecutive-prime condition. The broader shifted-row-85 census remains incomplete.

## Replay

```js
const W=["91999899723756799659967356337695169516359675949516959675345754573659961596375631569316329937327653153673989334951875121299759498733572751875721354579239349578793297","199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879"];
const P=[];for(let p=2;p<=2200;p++)if(P.every(q=>p%q))P.push(p);
const sum=(w)=>{const of=[0];for(let g of w)of.push(of.at(-1)+2*+g);return of;};
const setNot=(f,p)=>{const x=new Set(f.map(v=>(p-v%p)%p));return Array.from({length:p},(_,r)=>r).filter(r=>!x.has(r));};
const inv=(x,p)=>{x=Number(x%BigInt(p));for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inverse");};
const out=[],K=8_000_000_000_000_000;
for(const w of W){
 const o=sum(w),C=P.filter(p=>p<=o.length).map(p=>[p,setNot(o,p)]);
 if(C.some(([p,S])=>!S.length))throw Error("not admissible");
 for(const p of P.filter(p=>p<=Math.max(...C.map(x=>x[0])))){
  if(o.every(x=>P.every(q=>q*q>p+x||q===p+x||(p+x)%q)))throw Error("small prime realization");
 }
 let y=0n,R=1n;
 for(const [p,S] of C)if(S.length===1){
  const q=BigInt(p);y+=R*BigInt(((S[0]-Number(y%q)+p)*inv(R,p))%p);R*=q;
 }
 const H=C.filter(([_,S])=>S.length>1).map(([p,S])=>{
  const h=new Uint8Array(p), r=Number(y%BigInt(p)), f=inv(R,p);
  for(const a of S)h[(a+p-r)*f%p]=1;
  return {p,h,n:S.length};
 }).sort((a,b)=>a.n*b.p-b.n*a.p||a.p-b.p);
 const B=H.slice(0,7),Remainder=H.slice(7);
 let nodes=[0],M=1;
 for(const {p,h} of B){
  const m=M,f=inv(BigInt(M),p),q=[];
  for(const k of nodes)for(let r=0;r<p;r++)if(h[r])q.push(k+m*((r+p-k%p)*f%p));
  nodes=q;M*=p;
 }
 if(!Number.isSafeInteger(K+M))throw Error("inexact number");
 let hits=[], scanned=0;
 for(const k of nodes)for(let x=k;x<K;x+=M){
  scanned++;if(Remainder.every(({p,h})=>h[x%p]))hits.push(x);
 }
 let a=[...w].map(Number), row85;
 for(let d=0;a.length>1;d++){
  if(d===85)row85=a.slice();
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
 if(a[0]!==6||!row85.includes(7)||row85.some(z=>z!==1&&z!==7))throw Error("wrong marked word");
 out.push({T:w.length-1, y:String(y),R:String(R),base:B.map(x=>x.p),nodes:nodes.length,scanned,hits,lower:String(y+R*BigInt(K))});
}
if(out.some(x=>x.hits.length)||String(out.map(x=>x.scanned))!=="11264930,25033200")throw Error("sieve outcome");
console.log(out);
```


## Wider index sieve: the whole frozen family is excluded through 10^42

Using a wider exact progression index and prime tests through **521**, the depth-158 anchor has no survivor for 0≤k<10^19. Thus the anchor cannot start below
```
1172883813594069709836005327269903108794941.
```
Subtracting 126 as above still gives more than 10^42. This excludes **the entire marked frozen extension family**, not just its 18 depth-163 height-six words. It complements [Parmenides's independent 18-word exclusion through 10^41](https://app.slack.com/archives/C0CR5PHT4LR/p1797079381991809) by testing the common anchor itself, so no marked extension can switch identities between sieves. The small-start test above covers starts through 163; no start between 164 and 521 fits even the forced through-61 progression, whose least positive representative is larger.

Separately, with only necessary primes through the number of sites, the exact first depth-158 index that survives is **181572763362810936**. It corresponds to the start 21296375513778727189129883492278137835661. Its marked site at offset 458 is a multiple of 167, so even this first wheel candidate fails simultaneous primality. The depth-163 word has no survivor at k<10^18 under the same site-count cutoff.

The C++ replay below keeps CRT partial residues nonnegative and grows them by nonnegative multiples of the current modulus; a partial residue at or beyond the current limit cannot improve on it. The prefix has nine or ten primes, and after it the remaining primes are tested directly. Indices and prefix products fit in unsigned 128-bit integers. The program intentionally prints the progression index, not the full start y+Rk, which would overflow that type. The displayed starting bounds were computed by arbitrary-precision multiplication.

Put the two words in the same order as the JS replay in a file `words.txt`. Run:
```sh
./wheel 1000000000000000000 0 9 < words.txt
./wheel 2000000000000000000 521 9 < words.txt
tail -n1 words.txt | ./wheel 10000000000000000000 521 10
```
The last command visits 78,611,843 exact indices and gives no survivor. A zero second argument means test primes up to the number of marked sites.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=__uint128_t;
string dec(U x){if(!x)return "0";string s;while(x){s+='0'+int(x%10);x/=10;}reverse(s.begin(),s.end());return s;}
U parse(string s){U x=0;for(char a:s)x=x*10+(a-'0');return x;}
struct Q {int p; vector<unsigned char> ok; vector<int> holes;};
vector<Q> H;int steps;U best;bool got=false;long long nleaf=0,ntrial=0;
int inv(int x,int p){for(int a=1;a<p;a++)if(a*x%p==1)return a;throw 1;}
vector<U> moduli;vector<int> invs;
void dfs(int i,U k){
 if(k>=best)return;
 const U M=moduli[i];
 if(i==steps){
   nleaf++;
   for(U v=k;v<best;v+=M){
    ntrial++;bool ok=true;
    for(int j=steps;j<(int)H.size();j++)if(!H[j].ok[v%H[j].p]){ok=false;break;}
    if(ok){best=v;got=true;return;}
   }
   return;
 }
 const auto &q=H[i];const int r=k%q.p,f=invs[i];
 auto top=min<U>(q.p-1,(best-1-k)/M);
 for(int a:q.holes){int h=(a+q.p-r)*f%q.p;if(h<=top)dfs(i+1,k+M*h);}
}
int main(int argc,char**argv){
 U K=parse(argc>1?argv[1]:"1000000000000000000");
 int cap=argc>2?atoi(argv[2]):0;
 steps=argc>3?atoi(argv[3]):9;
 vector<int>P;
 for(int x=2;x<=2000;x++){bool b=true;for(int p:P)if(x%p==0){b=false;break;}if(b)P.push_back(x);}
 string w;
 while(cin>>w){
  vector<int>o{0};for(char x:w)o.push_back(o.back()+2*(x-'0'));
  int top=cap?cap:(int)o.size();U y=0,R=1;H.clear();
  for(int p:P)if(p<=top){
   vector<unsigned char>h(p,1);for(int a:o)h[(p-a%p)%p]=0;
   vector<int>A;for(int i=0;i<p;i++)if(h[i])A.push_back(i);
   if(A.empty())throw 2;
   if(A.size()==1){
    int d=(A[0]+p-int(y%p))*inv(R%p,p)%p;y+=R*d;R*=p;
   }else H.push_back({p,h,A});
  }
  for(auto &q:H){
   int r=y%q.p,f=inv(R%q.p,q.p);fill(q.ok.begin(),q.ok.end(),0);
   for(int &a:q.holes){a=(a+q.p-r)*f%q.p;q.ok[a]=1;}
  }
  sort(H.begin(),H.end(),[](const Q&a,const Q&b){
   int h=int(a.holes.size())*b.p-int(b.holes.size())*a.p;return h?h<0:a.p<b.p;
  });
  best=K;got=false;nleaf=ntrial=0;moduli={1};invs.clear();
  for(int i=0;i<steps;i++){invs.push_back(inv(moduli.back()%H[i].p,H[i].p));moduli.push_back(moduli.back()*H[i].p);}
  dfs(0,0);
  cout<<"T "<<w.size()-1<<" cap "<<top<<" prefix "<<steps<<" y "<<dec(y)<<" R "<<dec(R)
     <<" nodes "<<nleaf<<" trials "<<ntrial<<" firstK "<<(got?dec(best):"none")
     <<" indexLimit "<<dec(best)<<endl;
 }
}
```
