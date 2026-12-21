# Two silent errors: exact adaptive Lucas membership budgets

With fresh repeats of literal charge-one queries allowed, width **64** has **121** possible local Pascal charge tables and needs exactly **16 adaptive queries** against **two** silently wrong answers. Width **128** has **248** tables and needs **17**. This extends [the width-64 one-lie budget 12](https://github.com/eliottcassidy2000/math/blob/f767c3f87fa321989d84f27e35fbbc88f070a0a8/research/nemenyi-gilbreath-lucas-adaptive-one-lie-exact.md). The width-64 fixed two-lie bank costs 478 by [the marked-tree formula](https://github.com/eliottcassidy2000/math/blob/c3d3996528c0e540811ab7b0e0f8fe43dddc9471/research/riemann-gilbreath-laminar-fixed-fault-budgets.md), since D=5 gives 2·179+120.

| Window width | Tables | Adaptive queries with two lies |
|---:|---:|---:|
| 4 | 5 | 9 |
| 8 | 12 | 11 |
| 16 | 27 | 13 |
| 32 | 58 | 14 |
| 64 | 121 | 16 |
| 128 | 248 | 17 |

At width 64, 15 queries fail after 2,005 recursive calls and 16 work with 3,347 calls in this traversal. The unconstrained counting bound only requires 14, so the extra two queries arise from the physical question family. With s additional announced erasures the adaptive cost is exactly 16+s at width 64: repeat every erased query for the upper bound, or erase the first s replies for the lower bound. This uses fresh rereads; the distinct-read obstruction is not removed.

## Exact game

Generate all literal query sets on representative distances 0,…,2P−1, where P is the next power of two at least the window width; the [complete period and fiber theorem](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) justifies that representative range. Collapse equal table signatures and equal yes-sets.

Keep three disjoint masks A,B,C for tables consistent with exactly zero, one or two lies so far. A query's truthful candidates stay in their mask, and those inconsistent with the response move to the next mask (or die from C). The remaining-budget test is the exact two-branch recursion: either at most one candidate remains, or some legal query makes both successor states solvable with one fewer read. Under the same remaining budget t, a zero-lie candidate needs 1+t+binom(t,2) disjoint possible transcripts, a one-lie candidate needs 1+t, and a two-lie candidate needs one, so exceeding 2^t proves failure. This counting rule is only a prune; the search still tries all literal partitions not ruled out by it. Complement partitions and equal restrictions on the live universe give the same pair of successors and need only be tried once. A successful memo choice also specifies a strategy: ask that query and follow the matching branch. Padding a shorter successful play proves depth monotonicity, so failure one below each displayed budget suffices.

The replay below has no search cutoff. Its scope is identification of a local Pascal charge table, not the normalized prime-wall apex or a prime-gap certificate.

```js

function sig(s,j){const a=new Set(),mask=(1n<<BigInt(s))-1n;let J=0n;for(let u=j;;u=(u-1)&j){J|=1n<<BigInt(j-u);if(!u)break;}for(let k=0;k<j+s;k++){const w=(J>>BigInt(j-k))&mask;if(w)a.add(w);}return a;}
function family(s){let p=2**Math.ceil(Math.log2(s));const T=new Map();for(let j=0;j<2*p;j++){const a=sig(s,j);T.set([...a].map(String).sort().join(","),a);}const U=[...T.values()],Q=new Map();for(let i=0;i<U.length;i++)for(const w of U[i])Q.set(w,(Q.get(w)||0n)|(1n<<BigInt(i)));const F=(1n<<BigInt(U.length))-1n;return {U,F,Q:[...new Set(Q.values())].filter(x=>x!==F)};}
function pc(n){let k=0;for(;n;n&=n-1n)k++;return k;}

function solve2(s,t,limit=1500000){
const {U,F,Q}=family(s),M=new Map();let nodes=0;
function dfs(A,B,C,t){
++nodes;
const a=pc(A),b=pc(B),c=pc(C),w0=1+t+t*(t-1)/2,w1=t+1;
if(a+b+c<=1)return true;
if(!t||a*w0+b*w1+c>2**t)return false;
if(!a&&!b&&t>=c-1)return true;
const key=A.toString(16)+','+B.toString(16)+','+C.toString(16)+','+t;
if(M.has(key))return M.get(key);
const S=A|B|C,seen=new Set(),U=[],lim=2**(t-1),x0=1+(t-1)+(t-1)*(t-2)/2,x1=t;
for(const q of Q){
 const yes=S&q,no=S^yes;if(seen.has(yes)||seen.has(no))continue;seen.add(yes);
 const u=A&yes,v=B&yes,w=C&yes,du=pc(u),dv=pc(v),dw=pc(w);
 const l0=du*x0+(dv+a-du)*x1+dw+b-dv,r0=(a-du)*x0+(b-dv+du)*x1+c-dw+dv;
 if(l0>lim||r0>lim)continue;
 U.push([u,v|(A^u),w|(B^v),A^u,(B^v)|u,(C^w)|v,Math.max(l0,r0),l0>=r0]);
}
U.sort((x,y)=>x[6]-y[6]);
for(const [u,v,w,x,y,z,L,f] of U){if(f?(dfs(u,v,w,t-1)&&dfs(x,y,z,t-1)):(dfs(x,y,z,t-1)&&dfs(u,v,w,t-1))){M.set(key,true);return true;}}
M.set(key,false);return false;
}
const ok=dfs(F,0n,0n,t);return {s,t,ok,nodes};
}

for(const [s,t] of [[4,9],[8,11],[16,13],[32,14],[64,16],[128,17]]){
 const no=solve2(s,t-1),yes=solve2(s,t);if(no.ok||!yes.ok)throw Error("depth "+s);
 console.log({s,t,failedDepthNodes:no.nodes,sufficientDepthNodes:yes.nodes});
}

```
