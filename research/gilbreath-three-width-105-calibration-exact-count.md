# Counting minimum-exception shared calibrations at period 105

This counts the single common bit for slots 4,9,10 at widths 10,13,15 of the [three-width frontier](https://github.com/eliottcassidy2000/math/blob/171165d9d17c004616ef5c504c13a54b407cec50/research/gilbreath-three-sharp-widths-common-calibration-period-frontier.md). With shared starts there are exactly **2^69** calibrations up to global bit complement, each with the two literal exceptions 2 and 16. With independently allowed starts there are exactly **2^58**, each with literal exceptions 2,12,16. The binary word is a coloring of possible half-gap readings, not a word of primality tests.

More generally, for background period 105k with no extra odd wheel primes (gcd(k,11·13·17·19·23·29·31)=1), the numbers are **2^(74k−5)** and **2^(62k−4)** respectively. Here a background of smaller least period is allowed when it is also 105k-periodic.

## Proof

Use the ordered anchor list [2,4,6,8,10,12,16]. The necessary seven-bit anchor equations in the linked frontier have just assignments 7 and 120, in little-endian order, in both cases. Normalize by 120, with literal colors 0,0,0,1,1,1,1. The known feasible calibration proves at once that all observed fixed-vs-fixed edges respect those colors, and that finite comparisons at exceptionally overridden integers do, too.

If an ambiguous record observes a free half-gap x rather than a literal anchor, its comparison forces the background color of x modulo 105, unless x is an exception. Determine its first-hit depth in each prefix with the last slot withheld, for all sufficiently large x: each fold is affine along the ray, with sign fixed by the leading coefficient. Accumulate the largest real crossing of every comparison encountered, and also the root of leading value 1 whenever the slope is nonzero. After the largest floor, the formal first-hit depths are exact. In these templates neither prefix remains fully live beyond this bound, and the largest bound is 70. Whenever those eventual depths differ, independently solve the local wheel constraints at every prime, including free common tail residues. The allowed phases are an exact Cartesian product by CRT. Any allowed residue class can be made arbitrarily large, avoiding all coincident literal values. Primes >31 cannot exhaust the available residues even for the union of both tapes. Thus each forced tail class is realized by arbitrarily large wheel-admissible tapes, not just by an affine relaxation.

For smaller x, fold the literal prefix. Unequal depths already discovered inside the prefix permit the same residue-product test for a still-free tail. Equal failed depths cannot change. When both prefixes remain live, reverse their right-edge folds on output 1 to get a finite candidate set for the common final gap. With a pinned last label, just fold the full word. This exact finite first-hit pass adds **no** new forced background class over and above the ray calculation, in either model.

Width ten has the single form [the trigram family](https://github.com/eliottcassidy2000/math/blob/78e000a173413183c26a9bcb452fa08f3fc3337d/research/heraclitus-gilbreath-sharp-width-ten-one-bit-five-wheel.md), with free observed value b≥18 and depths 4 and 3 independent of its final gap. Allowing the common final gap to be arbitrary captures all identifications of that gap with another label. The width-ten part forces the classes [33,48,63,78,93] with shared starts, and [18,33,48,63,78,93] with separate starts. In particular the additional width-ten phase 18 is genuinely disallowed under common starts, not just absent from one CRT representative.

| Start convention | Classes forced by arbitrarily large values | Additional isolated literals | Free classes at 105 |
|---|---:|---:|---:|
| Shared | 31 | 5 | 69 |
| Separate | 43 | 4 | 58 |

The isolated literals are 4,6,8,10,12 in the shared case and 4,6,8,10 in the separate case. No comparison has two free queried values, so every remaining class can be chosen independently. For the displayed composite periods the only wheel primes dividing the period are still 3,5,7, and every forced tail class fills all k lifts. Exceptional backgrounds and nonexceptional literals bind only their own positions. The finite comparisons are already covered by those tails even at each lift. This proves the formulas. If new wheel primes divide the period, the same replay computes a different count; for example at 1155 the free exponents are 842 and 692, not the smooth-period formulas.

This is an exact calibration classification for local-wheel-compatible records. It neither realizes the tapes as prime windows nor changes the open leading column anchored at 2.

## Replay

Build K and R and the anchor constraints as in the [frontier](https://github.com/eliottcassidy2000/math/blob/171165d9d17c004616ef5c504c13a54b407cec50/research/gilbreath-three-sharp-widths-common-calibration-period-frontier.md). Run the following on K,R (36 and 22 templates); the finite pass is independent of any speculative gap cap. For the lifted periods the same algorithm applies, provided the anchor rigidity and isolated literal conditions are imposed from period 105 or verified directly. In detail the literal anchor rigidity for periods with no extra wheel prime follows by the very same family-overlap CRT argument as at 105.

```js

function solve(K,R,J,d=105){
const P=[3,5,7,11,13,17,19,23,29,31], ref=x=>x===12||x===16||![2,6].includes(x)&&[2,3,6,7,8,10].includes(x%15), E=new Set(J?[2,16]:[2,12,16]),forced=new Map(),origin=new Map();
function put(r,c,s){if(forced.has(r)&&forced.get(r)!==c)throw Error("contradiction "+r+" "+s+" "+origin.get(r));forced.set(r,c);if(!origin.has(r))origin.set(r,s);}
const dep=w=>{let n=0;for(;w.length&&w[0]===1;n++)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return n;};
function inverse(w){let Q=[1],T=[];for(;w.length;w=w.slice(1).map((x,i)=>Math.abs(x-w[i])))T.push(w.at(-1));for(const b of T.reverse())Q=[...new Set(Q.flatMap(z=>[b+z,...(b>=z?[b-z]:[])]))];return Q;}
function stable(w){let B=0,j=0;
 while(w.length){const [a,b]=w[0];if(a!==0){B=Math.max(B,Math.floor((1-b)/a));break;}if(b!==1)break;
 w=w.slice(1).map(([a,b],i)=>{a-=w[i][0];b-=w[i][1];if(a!==0)B=Math.max(B,Math.floor(-b/a));return a<0||a===0&&b<0?[-a,-b]:[a,b];});j++;
 }return [j,B];}
function wheel(A,B,p){const m=w=>{let s=0,h=1n;for(const z of w){s=(s+2*z)%p;h|=1n<<BigInt(s);}return h;};const x=m(A),y=m(B),q=(1n<<BigInt(p))-1n;return J?(x|y)!==q:x!==q&&y!==q;}
for(const a of [2,4,6,8,10,12,16])put(a%d,+(E.has(a)?!ref(a):ref(a)),"literal "+a);
let max=0, finite=new Set(), tails=new Set(), tri=[];
function row(a,b,V,i,tg=false){
 const z=[a[i],b[i]].find(k=>V[k]==null);if(z===undefined)return;
 const r=V[a[i]===z?b[i]:a[i]],w=V.findIndex((v,k)=>v==null&&k!==z);
 if(r==null||w>=0&&(a.slice(0,-1).includes(w)||b.slice(0,-1).includes(w)||a.at(-1)!==b.at(-1)))throw Error("extra free slot");
 const pre=w=>w.slice(0,-1).map(i=>i===z?[1,0]:[0,V[i]]);
 const [A,L]=stable(pre(a)),[B,M]=stable(pre(b)),U=Math.max(L,M);max=Math.max(max,U);
 if(A===a.length-1||B===b.length-1)throw Error("all-large full prefix live");
 const xwheel=(x,p,t)=>{const v=V.slice();v[z]=x;if(w>=0)v[w]=t;return wheel(a.map(i=>v[i]),b.map(i=>v[i]),p);};
 const allows=(x,p)=>w<0?xwheel(x,p):[...Array(p).keys()].some(t=>xwheel(x,p,t));
 if(A!==B){
   const S=P.map(p=>[...Array(p).keys()].filter(x=>allows(x,p)));if(S.every(s=>s.length))for(let j=0;j<d;j++)if(P.every((p,k)=>d%p!==0||S[k].includes(j%p))){put(j,+!ref(r),"width "+a.length+" pump "+r);tails.add(j);if(tg)tri.push(j);}
 }
 if(tg)return;
 for(let x=1;x<=U;x++){if(V.includes(x))continue;
 const v=V.slice();v[z]=x;let yes=false;
 if(w<0){yes=dep(a.map(i=>v[i]))!==dep(b.map(i=>v[i]))&&P.every(p=>allows(x,p));}
 else{
 const A=a.slice(0,-1).map(i=>v[i]),B=b.slice(0,-1).map(i=>v[i]),l=dep(A),m=dep(B);
 if(l!==m)yes=P.every(p=>allows(x,p));
 else if(l===A.length)yes=[...new Set([...inverse(A),...inverse(B)])].some(t=>t>0&&!v.includes(t)&&dep([...A,t])!==dep([...B,t])&&P.every(p=>xwheel(x,p,t)));
 }
 if(yes&&!E.has(x)){put(x%d,+!ref(r),"width "+a.length+" literal "+x+" vs "+r);finite.add(x%d);}
 }
}
for(const [a,b,V] of K)row(a,b,V,8);
for(const [a,b,V] of R)row(a,b,V,9);
row([0,1,2,3,4,1,2,4,1,5],[0,1,2,4,1,2,3,4,1,5],[1,2,4,6,null,null],3,true);
return {max,forced:[...forced].sort((x,y)=>x[0]-y[0]),tails:[...tails].sort((a,b)=>a-b),finite:[...finite].sort((a,b)=>a-b),tri,free:[...Array(d).keys()].filter(j=>!forced.has(j)),nonPump:[...forced.keys()].filter(j=>!tails.has(j)),origin:[...origin]};
}

for(const J of [true,false]){
 const t=solve(K,R,J);if(t.free.length!==(J?69:58)||
 t.tails.length!==(J?31:43)||t.max!==70||
 t.finite.some(j=>!t.tails.includes(j)))throw Error('census');
}
```
