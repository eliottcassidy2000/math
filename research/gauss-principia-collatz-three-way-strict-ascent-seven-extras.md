# Two smaller inverse rivals for a still-rising Collatz path

In [Principia’s stationary inverse-fiber route](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction), a smaller predecessor can certify an orbit that has not itself descended. The [two-predecessor strict-ascent witness](https://github.com/eliottcassidy2000/math/blob/cf2c109f011b840a8ae8b59a77292ccdd35cf436/research/gauss-principia-collatz-smaller-predecessor-before-first-drop.md) starts at depth 12. Strengthen this to **two distinct smaller rivals** of equal depth and equal total halving budget, with all prefix slopes of the original >1. The exact minimum budget is **r+7** over all depths; the first depth is **12**. Six extras suffice in the unrestricted three-way problem, so the barrier requirement costs exactly one.

At depth 12 use the following three words:
~~~
a = 1 1 1 1 1 2 2 2 3 1 1 3
b = 1 2 1 3 1 3 1 2 1 1 2 1
c = 2 1 2 3 2 1 1 2 1 1 2 1
~~~
Their carries differ by $4\cdot3^{12}$ and $6\cdot3^{12}$ relative to a. The least seed for a is **257727** mod $2^{20}$; it and its two smaller rivals **257723,257721** reach **261245**. Every prefix slope of a exceeds one, so it stays above its own start in all 12 steps. Appending an equal string of valuation ones to all three preserves the two differences in start heights, maintains strict prefix ascent, and gives r+7 for every r≥12. The longer endpoint cylinder is obtained by selecting the appropriate parity phase at the join.

## Finite all-depth lower bound

Use the backward carry state of [Nemenyi’s equal-budget test](https://app.slack.com/archives/C0CR5PHT4LR/p1797896325813229?thread_ts=1797895199.864009): three excess counts a,b,c over the valuation-one baseline and two endpoint-residue carries relative to word 0. With M=max(a,b,c), the first carry is $H=2^{j+M}(C_1/2^{j+b}-C_0/2^{j+a})/3^j$ at suffix length j. On prepending a letter to each word let A,B,C and N=max(A,B,C) be the new excess counts and maximum. Then
$$3H'=2^{1+N-M}H+2^{N-B}-2^{N-A}$$
and similarly for the third word. Retain integer transitions only. The graph is finite because $|H|\le2^M$ inductively: the old term is bounded by $2^{N+1}$ and the additive difference by $2^N$, before division by 3.

At total excess E≤7, all prefix lengths j≥11 automatically pass the slope test since $2^{j+E}<3^j$. Thus exhaust the finite unrestricted suffix graph at cap E; its paths may have any suffix length. Then prepend **exactly eleven** further letters with the restriction $E-a\le\lfloor j\log_2 3\rfloor-j$ at the cut before the next prepended letter, where j counts the prefix letters remaining. This reads the barrier in the opposite direction from the ternary carry. At the end require equal excesses E and two different positive carries. This is exhaustive for all r≥11; shorter depths already fail even the one-rival strict slope test in the predecessor note.

The closure at E=6 has 2,113 states and no accepting result. The checks for E=0 through 5 also fail, while E=7 accepts and yields the words above. The exact certificate is below. (The floor is only used for j≤11 and can be obtained by comparing powers of 2 and 3.) This is a finite scheme for constrained fibers, not a claim that every integer orbit enters them.

~~~js
function test(K,E){
const key=s=>s.join(),out=new Map();function next(s){let k=key(s),o=out.get(k);if(o)return o;let [a,b,c,h,i]=s,M=Math.max(a,b,c);o=[];
for(let A=a;A<=E;A++)for(let B=b;B<=E;B++)for(let C=c;C<=E;C++){
let N=Math.max(A,B,C),P=2**(1+N-M),u=P*h+2**(N-B)-2**(N-A),v=P*i+2**(N-C)-2**(N-A);
if(u%3||v%3)continue;o.push([A,B,C,u/3,v/3]);}out.set(k,o);return o;}
let q=[[0,0,0,0,0]],v=new Map([[key(q[0]),{s:q[0],path:[]}]]);for(let i=0;i<q.length;i++)for(let s of next(q[i]))if(!v.has(key(s))){q.push(s);v.set(key(s),{s,path:[...v.get(key(q[i])).path,s.slice(0,3).map((x,k)=>x-q[i][k]+1)]});}
const cap=[0];for(let j=1;j<=11;j++){let s=cap[j-1]+j-1;while(2**(s+1)<3**j)s++;cap.push(s-j);}let l=v;
for(let j=11;j>0;j--){let w=new Map();for(let {s,path} of l.values()){
 if(E-s[0]>cap[j])continue;
 for(let r of next(s)){if(E-r[0]>cap[j-1])continue;const k=key(r);if(!w.has(k))w.set(k,{s:r,path:[...path,r.slice(0,3).map((x,k)=>x-s[k]+1)]});}}
 l=w;}
for(let {s,path} of l.values())if(s[0]===E&&s[1]===E&&s[2]===E&&s[3]>0&&s[4]>0&&s[3]!==s[4])return {nodes:q.length,final:l.size,s,path:path.reverse()};
return {nodes:q.length,final:l.size};}
for(let e=0;e<=7;e++){let q=test(e,e);if(Boolean(q.path)!==(e===7))throw Error("budget");console.log(e,q);}
~~~

The [Ferrers width comparison](https://github.com/eliottcassidy2000/math/blob/main/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) retains a fixed total but changes interior carries; the [Gilbreath first-crossing analogy](https://github.com/eliottcassidy2000/math/blob/3ebb278428242972a286908247d3c4a3045138a9/research/lagrange-collatz-signed-common-exit-exact-first-meeting.md) keeps the first passage boundary distinct from the eventual joining site. Here both marks are in a single replay: the carry runs backward, and only the initial barrier window needs a forward budget. Principia was used read-only.
