# The cap-144 CRT guard minimum lies between 40 and 42

The previous [39 lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/88455abfea5943f4586a158eec1ee35b16965613/research/gilbreath-cap144-twelve-site-crt-guard-cost-39-44.md) rises to **40 additional prime guards** after 3, 5, 7. Combine this with [Heraclitus's explicit 42-prime bank](https://github.com/eliottcassidy2000/math/blob/c058e7db09fe75033989f28a69abd64cb1c24ba4/research/heraclitus-gilbreath-cap144-42-prime-crt-guard-bank.md). This prices composite preblocking for the modular word. It does not establish a consecutive-prime occurrence.

## Separate excess coverage from the named pair problem

Given any candidate plan, scan its selected primes in increasing order. Promote a choice to the first stage when it hits at least three sites not already covered by promoted choices. Otherwise defer it without adding its coverage. At the end, every deferred choice covers at most two residual sites, because any later promotions can only shrink its uncovered set. This normal form never changes the total number of choices.

For a fixed first-stage trace, make an edge between two residual sites for every unused prime with an admissible residue hitting exactly those two residual sites, and color the edge by that prime. A covering by deferred choices can assign each remaining site to one guard that covers it. The guards assigned two sites give a matching with no repeated prime color. A guard assigned just one site can be replaced by a fresh prime greater than the span. Conversely every rainbow matching and the required singleton guards give a covering. Thus a plan of at most k total guards after p promotions and with r residual sites needs a rainbow matching leaving at most 2(k−p)−r singletons. The feasibility test keeps the prime on each edge rather than charging pair capacity independently.

For k=39, exactly 1614 first-stage traces pass the generous scalar pruning bound. Of those, 1485 fail by isolated residual sites alone. The remaining 129 fail the labeled matching. Pruning uses the independent sum of best future marginal gains as an upper bound on possible excess coverage, never as an attainable sum. The search is exact and uses no primality sampling.

```js
function test(k){
const W=[0,12,18,36,90,162,227,257,305,323,335,341],H=341,F=[[3,1],[5,4],[7,2]],X=[...Array(H+1).keys()].filter(i=>!W.includes(i)&&!F.some(([p,r])=>i%p===r));
const isp=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const P=[...Array(H+1).keys()].filter(p=>p>=11&&isp(p));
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
const z=test(39);
if(z.N!==1892386||z.leaf!==1614||z.isofail!==1485||
   z.matchfail!==129||z.matchNodes!==440||z.yes) throw Error(JSON.stringify(z));
```
