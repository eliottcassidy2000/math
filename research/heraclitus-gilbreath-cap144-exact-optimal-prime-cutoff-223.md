# Prime 223 is necessary at the optimal cap-144 guard count

For the cap-144 twelve-site pattern, the [minimum CRT preblocking count is 40 additional primes](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md), after the three forced holes. The largest prime in a 40-guard bank is **at least 223**, and 223 is achievable. This closes the global cutoff left open by [Kaczynski's 223 bank and local rigidity](https://github.com/eliottcassidy2000/math/blob/2a70d67f99ad04f77cd3d9b64c03e3ef95a3c444/research/gilbreath-cap144-optimal-40-guard-cutoff-223-and-rigidity.md). The CRT modulus minimization is a different objective; no global modulus minimum is asserted. This is a modular preblocking theorem, not a claim that the marked sites occur on consecutive primes.

## Exact lower bound

Any smaller prime cutoff is at most 211. Apply the [promote-then-rainbow-match normalization](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md). Scan candidate guard primes in increasing order; keep a choice in the first stage if it adds at least three new sites, and defer the others. Every deferred choice meets at most two final uncovered sites. Assign each remaining site to one such guard; guards assigned two sites form a matching with different prime colors. For a trace with p promotions covering u sites, the necessary paired-edge count is 145−u−(40−p), or equivalently at most u−2p−65 sites may be left single. Test only pair edges with prime ≤211. **Allow arbitrary fresh singleton primes** as a relaxation, even though they would violate the cutoff. Failure in this larger model gives a valid bound for the restricted cutoff.

The exhaustive search visits **59,512,284** promotion nodes and **597,736** traces after the sum-of-best-marginals pruning. Isolated sites refute **481,376** traces outright; the remaining **116,360** fail the exact distinct-color matching test. Later choices can only reduce a hole's marginal gain, so the promotion pruning is an upper bound on attainable excess, not an assumption that maxima can be combined. Matching chooses a vertex, branches on its actual currently unused incident colors, and optionally spends one singleton. Its memo key retains the remaining sites, spent colors and singleton budget; no information needed by this relaxed completion is lost. An independent C++ implementation with fixed bitsets and no matching memoization reproduced all promotion counts and the exclusion: 587,233 matching nodes instead of 587,208, as expected from revisiting some states.

## Explicit upper bound

The certified 40 choices below have maximum prime 223. The first 18 choices are the same promotion stage as the [earlier cutoff-233 bank](https://github.com/eliottcassidy2000/math/blob/3043cf2212d94ae32df8723fec825eb22c02b8ba/research/gilbreath-cap144-exact-40-guards-cutoff-233.md); the last 22 pair its residual sites using different colors. In particular the old choices (137,123) and (233,87) are replaced by (197,123) and (173,87). For that *fixed* promotion stage, an independent exhaustive vertex matching found exactly two perfect rainbow pairings over all legal primes through the span 341, even allowing subpairs of holes meeting more than two residual sites. The exhibited swap lowers the cutoff but **increases** the modulus: its product ratio is (197·173)/(137·233)>1. The two objectives should not be conflated.

## Replay

Run as Node.js. The lower test is the previous normalization restricted to primes through 211, with the deliberately unrestricted singleton relaxation; the direct upper-bank check never uses that relaxation.

```js
function test(k){
const W=[0,12,18,36,90,162,227,257,305,323,335,341],H=341,F=[[3,1],[5,4],[7,2]],X=[...Array(H+1).keys()].filter(i=>!W.includes(i)&&!F.some(([p,r])=>i%p===r));
const isp=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const P=[...Array(H+1).keys()].filter(p=>p>=11&&p<=211&&isp(p));
const B=P.map(p=>[p,[...Array(p).keys()].filter(r=>W.every(x=>x%p!==r)).map(r=>{let L=[],A=new Int32Array(5),M=0n;for(let i=0;i<X.length;i++)if(X[i]%p===r){L.push(i);A[i>>>5]|=1<<(i&31);M|=1n<<BigInt(i);}return {r,L,A,M};}).filter(a=>a.L.length>=2).sort((a,b)=>b.L.length-a.L.length)]);
const b16=new Uint8Array(65536);for(let i=1;i<65536;i++)b16[i]=b16[i>>>1]+(i&1);
function pc(a){return b16[a&65535]+b16[a>>>16];}
function bc(a){let x=0;while(a){a&=a-1n;x++;}return x;}
const J=B.filter(([p,V])=>V.some(a=>a.L.length>=3)).map(([p,V])=>[p,V.filter(a=>a.L.length>=3)]);
const min=X.length-2*k;let N=0,leaf=0,isofail=0,matchfail=0,matchNodes=0,yes=null,plan=[],used=new Set(),full=(1n<<BigInt(X.length))-1n;
function evaluate(score,M){leaf++;let rem=full^M,spare=score-min;const G=Array.from({length:X.length},()=>[]),bits=X.map((_,i)=>1n<<BigInt(i));
for(const [p,V] of B)if(!used.has(p))for(const a of V){let lm=a.M&rem;if(lm&&bc(lm)===2){let [i,j]=a.L.filter(i=>lm&bits[i]);G[i].push([j,p,a.r]);G[j].push([i,p,a.r]);}}
let iso=0;for(let i=0;i<X.length;i++)if((rem&bits[i])&&!G[i].length)iso++;
if(iso>spare){isofail++;return;}
let sol=[],failed=new Set();
function go(R,b){matchNodes++;if(b<0)return false;if(!R)return true;let rr=R.toString(36)+":"+b+":"+[...used].sort((a,b)=>a-b).join(",");if(failed.has(rr))return false;
let m=-1,L=null;for(let i=0;i<X.length;i++)if(R&bits[i]){let v=G[i].filter(([j,p])=>(R&bits[j])&&!used.has(p));if(!L||v.length<L.length){m=i;L=v;if(!L.length)break;}}
R^=bits[m];for(let [j,p,r] of L){used.add(p);sol.push([p,r]);if(go(R^bits[j],b)){used.delete(p);return true;}sol.pop();used.delete(p);}
if(b){sol.push([null,X[m]]);if(go(R,b-1))return true;sol.pop();}failed.add(rr);return false;}
if(go(rem,spare)){yes={plan:plan.slice(),sol,score};}else matchfail++;}
function visit(i,score,C,M){N++;if(yes)return;let hi=score;for(let j=i;j<J.length;j++){let m=2;for(const a of J[j][1]){if(a.L.length<=m)break;let x=0;for(let t=0;t<5;t++)x+=pc(a.A[t]&~C[t]);if(x>m)m=x;}hi+=m-2;}if(hi<min)return;
if(i===J.length){evaluate(score,M);return;}
const [p,V]=J[i];for(const a of V){let dc=0;for(let t=0;t<5;t++)dc+=pc(a.A[t]&~C[t]);if(dc<=2)continue;plan.push([p,a.r]);used.add(p);visit(i+1,score+dc-2,C.map((v,j)=>v|a.A[j]),M|a.M);used.delete(p);plan.pop();if(yes)return;}
visit(i+1,score,C,M);}
visit(0,0,new Int32Array(5),0n);return {k,N,leaf,isofail,matchfail,matchNodes,yes};
}
const z=test(40);
if(z.N!==59512284||z.leaf!==597736||z.isofail!==481376||
   z.matchfail!==116360||z.matchNodes!==587208||z.yes)throw Error("exclusion");
const A=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,6],[37,4],[41,19],[43,38],[47,16],[53,47],[59,23],[61,3],[67,21],[71,42],[79,53],[89,35],[127,4],[149,96],[197,123],[107,58],[73,27],[83,37],[199,77],[109,71],[101,5],[157,95],[113,108],[97,48],[191,75],[173,87],[139,19],[223,8],[151,92],[181,146],[131,16],[103,85],[163,62],[193,122]];
const V=[0,12,18,36,90,162,227,257,305,323,335,341],F=[[3,1],[5,4],[7,2]];
const U=Array.from({length:342},(_,x)=>x).filter(x=>!V.includes(x)&&F.every(([p,r])=>x%p!==r));
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
if(A.length!==40||new Set(A.map(([p])=>p)).size!==40||Math.max(...A.map(([p])=>p))!==223||
   !A.every(([p,r])=>p>7&&prime(p)&&0<=r&&r<p&&V.every(x=>x%p!==r))||
   !U.every(x=>A.some(([p,r])=>x%p===r)))throw Error("bank");
```
