# Three-local Petersen reading: two wrong replies and up to six erasures

The [two-local adaptive frontier](https://github.com/eliottcassidy2000/math/blob/147c514ee8d0f0a48a20049df19d3218122e7524/research/hardy-petersen-two-local-adaptive-mixed-fault-frontier.md) reaches two lies in ten reads but cannot add an erasure without repeating probes. Allow XORs of **up to three** of the five physical flags, with each query still usable only once per branch. For exactly this ten-state observer, with two arbitrary wrong replies and e known erasures:

* For 0≤e≤6, the optimal adaptive depth is **10+e**, attained with the sharp **5+e touches per flag**.
* For e≥7 no such tree exists.
* The corresponding optimal fixed bank sizes for e=0,…,6 are **12,14,15,18,20,22,25**. In particular, allowing three-locality reduces the fixed two-lie bank from fifteen to twelve, but feedback still needs ten.

The [unrestricted recursive two-lie test](https://github.com/eliottcassidy2000/math/blob/0b1c589ca81a516419dd947d3a7ae115885a1a60/research/heraclitus-petersen-two-lie-adaptive-no-locality-penalty.md) already establishes the ten-read lower bound for arbitrary questions. Here is a search-free proof for ten messages, followed by the no-repeat extension with erasures.

## An elementary obstruction to nine questions

Write (a,b,c) for candidates needing zero, one, or two lies so far, and use the sphere inequality with q questions left: a(1+q+C(q,2))+b(1+q)+c≤2^q. For a single candidate every permitted future lie-position set gives a distinct reply history, even when the queries depend on earlier answers. If a tree can finish early, pad it to depth q.

After the first question with eight left, the two weights are 90+28a, with clean counts adding to ten; both fits force 5+5, leaving state (5,5,0). In the second question let i of the five clean and j of the five once-lied candidates favor one answer. Its successor weight, with seven left, is 45+21i+7j. The two successor weights sum to 230, and each is at most 128, forcing 3i+j∈{9,10,11}. Since 0≤j≤5, the clean counts must split 2+3. The adversary chooses the branch with three clean candidates.

With six left at the next step, three clean candidates cannot all stay on the same side: their weight alone is 3·22>64. They split 1+2, and the side with two clean also receives one newly once-lied candidate from the other side. It suffices to show that (2,1,0) cannot be solved in six. The two clean candidates must separate: two clean together at five left fill all 32 strings, leaving no room for the additional candidate even if it has used both lies. The truthful branch of the once-lied candidate then has at least (1,2,0) with five left.

Finally from (1,2,0), keeping even one of the once-lied candidates on the clean candidate's truthful branch raises that branch's four-question weight to at least 11+5+1=17>16. The other reply consequently has three candidates with one lie each still available. With four questions left that last state is impossible: the next question leaves at least two of the three on one truthful side, where they and the remaining candidate have weight at least 2·4+1>8 (if all three stay there, weight 12). This completes the argument for arbitrary adaptive questions, including repeats. Spending e erasures first gives depth at least 10+e in the mixed game.

## Physical touch cap and constructions

Some row pair differs at each singleton flag. For such a pair, an adversary can erase e disagreeing reads and split four remaining disagreeing replies with two lies on each candidate. Therefore at least 5+e touches of that particular flag are needed on some branch. Only 11 distinct tests of arity at most three touch any one flag: the singleton, four pairs, and six triples. This gives the ceiling. The supplied search finds a tree at all seven depths, each starting with mask 1. Independent verification follows every live transcript and checks touch limits, no rereads, depth, and unique decoded state. The respective live-leaf counts are **303, 2907, 15559, 61116, 196734, 549307, 1375767** (tree selection and hence leaf totals can vary).

For fixed banks the differences of the ten states cover exactly the masks 1,…,30, so the 25 allowable queries face just 30 constraints. The exact frontier below includes the number of labeled banks at minimum size. It was recomputed by two independent implementations.

| Target distance | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum distinct reads | 4 | 5 | 8 | 10 | 12 | 14 | 15 | 18 | 20 | 22 | 25 |
| Number of optimal banks | 125 | 12 | 155 | 15971 | 90 | 12040 | 1 | 1795 | 62 | 25 | 1 |

At distance seven the unique bank is all five singletons and all ten triples. It is the affine hyperplane of odd masks with the forbidden weight-five mask removed: each nonzero allowed difference separates eight masks of the full hyperplane, so survives at least seven. At distance ten the 25 optimal omissions are exactly the partitions of five flags into three blocks with profiles 3+1+1 or 2+2+1. The full bank has distances 11,14,13,12 for difference weights 1,2,3,4. At most one omitted query can touch each flag, so the omitted supports are disjoint. Any four disjoint nonempty supports consist either of singletons or of one pair and three singletons; some four-flag difference then separates at least three omitted queries against an allowance of two. For three omissions, profiles of total support smaller than five (1+1+1 or 2+1+1) likewise fail; both full-support profiles obey the allowance. This gives 10+15 choices. All of this is row identification with separately faulty answers, not corrupted upstream flags, a tournament switching verdict, or a shtuka construction.

## Replay

The adaptive solver modifies the cited two-local state recurrence by permitting triples and increasing the touch counters. The independent verifier uses explicit per-row reply discrepancies, rather than the solver's level-bit updates.

```js
const R=[3,6,12,24,17,11,22,13,26,21], U=1023;
const pc=Array.from({length:1<<15},(_,i)=>0);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const E=Array.from({length:31},(_,i)=>i+1).filter(i=>pc[i]<=3);
const Q=E.map(q=>R.reduce((m,x,i)=>m|((pc[x&q]&1)<<i),0));
function solve(N,e,T,cap){
 const bad=new Set();
 function f(a,b,c,n,k,used,d){
 if(pc[a|b|c]<=1)return true;
 const m=n-k,w=m*(m-1)/2, cost=(a,b,c,j)=>pc[a]*(T===2?1+j+j*(j-1)/2:T===1?1+j:1)+pc[b]*(T===2?1+j:1)+pc[c];
 if(m<1||cost(a,b,c,m)>2**m)return null;
 const key=[a,b,c,n,k,used].join();if(bad.has(key))return null;
 const P=[];
 for(let i=0;i<E.length;i++)if(!(used>>i&1)){
  let dn=d,badp=false;for(let j=0;j<5;j++)if(E[i]>>j&1){if((d>>(4*j)&15)>=cap){badp=true;break;}dn+=1<<(4*j);}if(badp)continue;
  const q=Q[i],v=[a&~q,(b&~q)|(T?a&q:0),(c&~q)|(T===2?b&q:0),a&q,(b&q)|(T?a&~q:0),(c&q)|(T===2?b&~q:0)];
  const s=Math.max(cost(...v.slice(0,3),m-1),cost(...v.slice(3),m-1));
  if(s<=2**(m-1))P.push([s,i,dn,v]);
 }
 P.sort((a,b)=>a[0]-b[0]);
 for(const [_,i,dn,v] of P){
  const u=used|1<<i;
  const er=k?f(a,b,c,n-1,k-1,u,dn):true;if(!er)continue;
  const l=f(...v.slice(0,3),n-1,k,u,dn);if(!l)continue;
  const r=f(...v.slice(3),n-1,k,u,dn);if(!r)continue;
  return [E[i],l,r,er];
 }
 bad.add(key);return null;
 }
 return f(U,0,0,N,e,0,0);
}function independent(tree,t,e,N,cap){
 function visit(node, states, er, used, touches, depth){
   const live=states.reduce((s,n)=>s+(n<=t),0);
   if(!live)return 0;
   if(node===true){if(live!==1)throw Error("ambiguous leaf");return 1;}
   if(!node||depth>=N)throw Error("depth or missing child");
   const [q,l,r,x]=node;
   if(pc[q]<1||pc[q]>3||(used&(1<<q)))throw Error("illegal address");
   const h=touches.map((n,i)=>n+(q>>i&1));if(Math.max(...h)>cap)throw Error("touch cap");
   const b=used|(1<<q);
   const child=z=>states.map((n,i)=>n+((pc[R[i]&q]&1)===z?0:1));
   return visit(l,child(0),er,b,h,depth+1)+visit(r,child(1),er,b,h,depth+1)+(er?visit(x,states,er-1,b,h,depth+1):0);
 }
 return visit(tree,R.map(()=>0),e,0,[0,0,0,0,0],0);
}
for(let e=0;e<=6;e++){
 const tree=solve(10+e,e,2,5+e);
 if(!tree||tree[0]!==1)throw Error("missing sharp witness "+e);
 console.log(e,independent(tree,2,e,10+e,5+e));
}
```

Fixed subset enumeration (C++17):
```cpp
#include<bits/stdc++.h>
using namespace std;
int main(){
 vector<int> masks;
 for(int x=1;x<32;x++)if(__builtin_popcount(x)<=3)masks.push_back(x);
 vector<int> across[25];
 for(int i=0;i<25;i++)for(int h=1;h<31;h++)if(__builtin_popcount(h&masks[i])%2)across[i].push_back(h);
 int hits[31]={},best[12],count[12]={},w[12]={};fill(best,best+12,100);int n=0,mask=0;
 for(int k=1;k<(1<<25);k++){
  int i=__builtin_ctz(k), bit=1<<i;mask^=bit;int d=mask&bit?1:-1;n+=d;
  for(int v:across[i])hits[v]+=d;
  if(n>best[11])continue;
  int D=11;for(int h=1;h<31&&D;h++)D=min(D,hits[h]);
  for(int h=1;h<=D;h++)if(n<=best[h]){
   if(n<best[h]){best[h]=n;count[h]=0;w[h]=mask;}
   count[h]++;
  }
 }
 for(int i=1;i<=11;i++){cout<<i<<' '<<best[i]<<' '<<count[i]<<':';for(int j=0;j<25;j++)if(w[i]>>j&1)cout<<' '<<masks[j];cout<<'\n';}
}
```
