# The five-vertex converse peak has an exact edge-fugacity threshold

Allow a pair of names to carry either no arc or exactly one directed arc. Let A_n(x) count the unlabelled partial tournaments with one weight x per occupied pair, and let S_n(x) count the self-converse ones with the same weight. This is an **unlabelled class weight**, not a labeled random-graph probability. For x>0 put P_n(x)=S_n(x)/A_n(x). The ordinary full-tournament fraction is its limit as x tends to infinity.

There is a unique adjacent-size crossing t between orders four and five: P_5<P_4 for 0<x<t and P_5>P_4 for x>t. Its value is about **8.6290893637**. On the other side, P_6<P_5 at every x>0, so level five is a local peak between four and six exactly above the crossing. This refines [the full-orientation result](https://github.com/eliottcassidy2000/math/blob/745b7d8ab1ada8029fbfec40a3aa8be9668d49cd/research/level-five-modular-euler-character-tournament-converse.md) and does not claim a global maximum over all orders at every activity.

## Computation and proof of uniqueness

For each permutation, follow the orbit of an unordered pair, with a sign bit for whether an orientation is swapped when the orbit closes. For the converse trace toggle the sign on every step. An orbit of length ℓ with net sign zero contributes 1+2x^ℓ (absent, or either consistent orientation). An orbit with net sign one contributes only 1, since all its arcs must be absent. Averaging the products over permutations gives ordinary and signed Burnside, degree by degree. This is the partial-board version of the level-five trace.

For D(x)=S_5(x)A_4(x)−S_4(x)A_5(x), the coefficients in degrees 3 through 16 are
```
-2,-26,-84,-210,-400,-638,-924,-1118,-1124,-902,-526,-210,-36,8.
```
Degrees zero through two vanish. Dividing by x^16 gives 8 minus a strictly decreasing positive sum of inverse powers, strictly increasing from −∞ to 8. The root is therefore unique. Integer evaluation brackets it between 8629/1000 and 863/100, with the lower value strictly below. The same signed Burnside calculation for S_6 A_5−S_5 A_6 gives strictly negative coefficients in every nonzero degree, proving the all-x comparison.

This gives a concrete test of the proposed MRB transfer. The scalar kernel k(n)=n^(1/n)−1 is bounded between 0 and e^(1/e)−1<1, by maximizing log(x)/x. If it is used literally as this fugacity, it is always on the dilute side, so it cannot make level five the local peak. A different link would have to change the read, not merely substitute the MRB kernel. Compare [Kurz's weighted projection corrections](https://arxiv.org/html/2612.18485v1#Sx2.SSx1), where retaining individual projection grades likewise distinguishes volume mechanisms, and the [archived full-orientation audit](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/two_edge_transport_20261102/ARITHMETIC_AND_SOURCE_AUDIT.md).

```js
function tab(n){const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);const ix=new Map(P.map(([i,j],k)=>[i*n+j,k]));const A=new Array(P.length+1).fill(0),S=A.slice();let f=0;
function read(g){f++;const u=P.map(([i,j])=>ix.get(Math.min(g[i],g[j])*n+Math.max(g[i],g[j]))),b=P.map(([i,j])=>g[i]>g[j]?1:0);for(const r of [0,1]){const h=new Set();let a=new Array(P.length+1).fill(0);a[0]=1;for(let j=0;j<P.length;j++)if(!h.has(j)){let k=j,d=0,c=0;do{h.add(k);c^=b[k]^r;d++;k=u[k]}while(j!==k);if(c===0)for(let v=P.length;v>=d;v--)a[v]+=2*a[v-d];}const q=r?S:A;for(let j=0;j<a.length;j++)q[j]+=a[j];}}
function gen(g,U){if(g.length===n){read(g);return}for(let j=0;j<n;j++)if(!(U&(1<<j)))gen([...g,j],U|(1<<j));}gen([],0);return [A,S].map(a=>a.map(x=>x/f));}
function mul(a,b){let q=new Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]+=a[i]*b[j];return q;}
const [A4,S4]=tab(4),[A5,S5]=tab(5),[A6,S6]=tab(6);
const diff=(a,b)=>a.map((x,j)=>x-b[j]);
const D=diff(mul(S5,A4),mul(S4,A5));
const E=diff(mul(S6,A5),mul(S5,A6));
if(D.slice(3).join()!=="-2,-26,-84,-210,-400,-638,-924,-1118,-1124,-902,-526,-210,-36,8")throw Error(D);
if(E.some(c=>c>0)||!E.some(c=>c<0))throw Error(E);
const evalNumer=(P,Q)=>D.reduce((v,c,i)=>v+BigInt(c)*P**BigInt(i)*Q**BigInt(D.length-1-i),0n);
if(evalNumer(8629n,1000n)>=0n||evalNumer(863n,100n)<=0n)throw Error("root bracket");
```
