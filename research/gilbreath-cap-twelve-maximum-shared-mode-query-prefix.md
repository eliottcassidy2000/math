# Three shared queries are possible, but four miss a noiseless deadline

Use the fixed family of 32 admissible maximal cap-twelve shapes. The phase may be supplied or left unknown, but the decoder learns which only after a prescribed common prefix of adaptive raw reads. Its deadlines remain five reads with known phase and six without. [Euler found a shared first read after enlarging the named installed pool to thirteen sites](https://github.com/eliottcassidy2000/math/blob/647642566bf9dde3a42285940996584665c90ec7/research/euler-cap-twelve-shared-first-read-extension.md); the global answer when one may design the prepared pool is:

| Queries made before the mode is revealed | Minimum prepared pool |
|---:|---:|
| 0 | 11 |
| 1 | **11** |
| 2 | **12** |
| 3 | **12** |
| 4 or more | **Impossible, even with all 165 sites** |

The zero-prefix case is [the joint eleven-site pool](https://github.com/eliottcassidy2000/math/blob/a1b031d3e766262739e83c770fedd2e79bf5a9da/research/gilbreath-cap-twelve-joint-eleven-site-pool-repairs.md). With one shared query the following eleven sites work, starting at 104:

    [39,104,31,134,11,156,26,147,128,86,62]

For three shared queries the following twelve sites work (hence also for two):

    [35,104,86,31,134,11,156,62,129,24,146,90]

The prefix is adaptive: the next site can depend on earlier raw answers, but not on whether the starting phase will be revealed.

## Exact transcript test

At a common prefix keep two sets of normalized shapes a,b: those compatible with phase zero and phase one, respectively. A source column m gives the zero-reply state (a minus m, b intersect m) and its complementary answer state. To meet the known-phase deadline it must bisect a and b separately at every prefix step. Selection is otherwise unrestricted. When the mode is revealed, test the two perfect continuation trees on a and b, and the joint perfect continuation tree on the two-phase state (a,b). There is no assumption that the known-phase and unknown-phase continuations share any additional query. A constant observation cannot be used by a perfect continuation tree, which also enforces no rereads.

The upper witnesses and the unrestricted four-prefix exclusion follow from this small state recursion. For the eleven-site lower bound, use the [nine disjoint support domains and four-pair obstruction](https://github.com/eliottcassidy2000/math/blob/c8a41e3731cf0e7ba01388d702f10b61b0ac1f61/research/gilbreath-cap-twelve-unconditional-label-cost-and-ten-site-footprint.md). Every eleven-site candidate consists of one choice from each domain plus two extras, at least one in the union of those four pair supports. Otherwise the original contradiction survives. Equal or complementary normalized columns can be combined for the census (an answer-complement merely swaps children in both phases). A bank with two equivalent physical cuts could discard one, and a ten-site bank already cannot reach the known-phase deadline. The remaining possibilities reduce to 43,996 distinct eleven-cut banks. Exactly 331 support a common first read, and none supports two.

## Exact replay

Start with A from the 32-shape wheel. A mask bit indexes a normalized shape. Both the two-phase state search and the enumeration are exact, not wall-clock limited.

~~~js
const W=[...A.values()], V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|(((w[j]>>1)&1)<<i),0));
const P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((x,j)=>((x^v[j])>>1)&1?[j]:[])));
const D0=[[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]], Q=[[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,67,68],[69,70,72,73,75,77,78,80,81,83,85,86,87,89,92,94,96],[57,58,60,62,65,95,96],[35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96]], J=[39,104,31,134,11,156,26,147,128,86,62], K=[35,104,86,31,134,11,156,62,129,24,146,90];
const norm=m=>m&1?~m:m, pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const D=D0.map(d=>[...new Map(d.map(x=>[norm(V[x]),x])).values()]);
const core=[...new Set(Q.flat())], all=[...new Map(V.flatMap((m,i)=>norm(m)?[[norm(m),i]]:[])).values()];
const extras=[...new Set(core.map(x=>norm(V[x])))].map(m=>core.find(i=>norm(V[i])===m));
const S=[...new Set(P.map(s=>s.join()))].map(s=>new Set(s.split(",").map(Number)));
const slope=S.map(s=>D.map(d=>d.reduce((m,x,i)=>m|(s.has(x)?1<<i:0),0)));
function mk(C){
 const M=new Map();
 function f(s){const n=pc(s);if(n<=1)return true;if(M.has(s))return M.get(s);
  for(const m of C){const a=m&s;if(pc(a)*2===n&&f(a)&&f(s^a)){M.set(s,true);return true;}}
  M.set(s,false);return false;}
 return f;
}
function prefix(bank,k){
 const C=[...new Set(bank.map(j=>norm(V[j])))].filter(Boolean), M=new Map(),N=new Map(), f=mk(C);
 if(!f(-1))return false;
 function sp(a,b){
  if(!b)return f(a);if(!a)return f(b);
  const n=pc(a)+pc(b),key=[a,b].join();if(M.has(key))return M.get(key);
  for(const m of C){const z=a&~m,w=b&m;
   if(2*(pc(z)+pc(w))===n&&sp(z,w)&&sp(a^z,b^w)){M.set(key,true);return true;}
  }
  M.set(key,false);return false;
 }
 function go(a,b,k){
  if(!k)return f(a)&&f(b)&&sp(a,b);
  const key=[a,b,k].join();if(N.has(key))return N.get(key);
  for(const m of C){const z=a&~m,w=b&m;
   if(2*pc(z)===pc(a)&&2*pc(w)===pc(b)&&go(z,w,k-1)&&go(a^z,b^w,k-1)){
    N.set(key,true);return true;}
  }
  N.set(key,false);return false;
 }
 return go(-1,-1,k);
}
if(!prefix(J,1)||!prefix(K,3)||prefix(all,4))throw Error("bad witness or maximum");
const cache=new Set();let common=0;
function rec(A,G,unused){
 if(!unused){
  const cls=G.map(i=>norm(V[i]));if(new Set(cls).size!==11)return;
  const key=cls.sort((a,b)=>a-b).join();if(cache.has(key))return;cache.add(key);
  if(prefix(G,1)){common++;if(prefix(G,2))throw Error("eleven-site two-prefix");}
  return;
 }
 const p=D.map((d,i)=>(unused>>i&1)?(1<<d.length)-1:0);
 for(const s of A){const a=slope[s];let j=-1;
  for(let i=0;i<p.length;i++)if(a[i]&p[i]){if(j>=0){j=-2;break;}j=i;}
  if(j===-1)return;if(j>=0)p[j]&=a[j];
 }
 let j=-1,z=100;for(let i=0;i<p.length;i++)if(unused>>i&1){
  const k=pc(p[i]);if(!k)return;if(k<z){z=k;j=i;}
 }
 for(let z=0;z<D[j].length;z++)if(p[j]>>z&1)
  rec(A.filter(i=>!(slope[i][j]>>z&1)),[...G,D[j][z]],unused^(1<<j));
}
const pairs=new Set();
for(let x of extras)for(let y of all){
 const a=norm(V[x]),b=norm(V[y]);if(a===b)continue;
 const id=[Math.min(a,b),Math.max(a,b)].join();if(pairs.has(id))continue;pairs.add(id);
 rec(S.flatMap((s,i)=>s.has(x)||s.has(y)?[]:[i]),[x,y],511);
}
if(cache.size!==43996||common!==331)throw Error("pool census");
~~~

This is a finite source-decoding result, not an assertion about actual maximal prime windows or the Rule 30 prize.
