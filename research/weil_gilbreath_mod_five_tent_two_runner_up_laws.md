# Two runner-up scale laws for the mod-five torsion tent

The [sharp margin for a different signed word](https://github.com/eliottcassidy2000/math/blob/e2022939fc1780144242c776f6e95f97a5eb44c4/research/gilbreath-mod-five-scale-law-exact-onset.md) does not give the next admissible span if a larger translation of the *same* word is allowed. Here are both frontiers, in the stabilized range s≥16017 of the [leading law](https://github.com/eliottcassidy2000/math/blob/bea93414ca8ea9cc1c0c6221c95d71c212b7a70f/research/weil_gilbreath_mod_five_tent_exact_stabilization_and_period.md).

- **Different word.** The runner-up is word 812 if 3∤s, and eventually word 598 if 3|s. Their span formulas are 76s+26m₈₁₂(s) and 52s+26m₅₉₈(s), where m is the smallest positive allowed translation on the applicable wheel. In the stabilized range only 14 scales violate this rule, all divisible by 3 and all won instead by word 171. The last one is 48,048: word 171 at m=3003 gives 2,768,766 instead of 2,810,808. The two-template runner-up rule is therefore permanent from 48,049, with no tie.
- **Different admissible gap word, including a new translation.** Take the leading signed word (87 or 155) and its second smallest admissible translation. This is the unique next packet at every scale from **195,196**. Below that, in the stabilized range, 21 scales strictly favor a changed signed word; the last is 180,180. The only ties with the second translation are 17,745 and 195,195. At 195,195 itself, word 598 at m=15015 ties the leading word 155 at m=30030.

The distinction is visible on s divisible by P=15015. Every possible translation is then a positive multiple of P, so changing the leading word to the next shape T=26 adds 2s, while taking its second translation adds 26P. They cross at s=13P=195195. The finite test below checks that no other residue postpones the onset.

## Why the verification is finite

In each CRT class use G, the product of small wheel primes dividing the scale; every m is at least G. For the different-word problem the designated second shape is the unique next-smallest admissible T (after dropping the leading word), as checked by the profile and unit-wheel mask census. The comparison incumbent uses its least translation m₀. A competitor costs at least one unit more in T, so it can tie or win only at s≤13(m₀−G); this leaves 115 stabilized scales. For the second-translation problem, start from the leading word's next lift m₁. A different signed word again increases T by at least one, and hence can tie or win only at s≤13(m₁−G). That leaves 325 scales to check. All these bounds use the full joint wheel, not one test at a time.

```js
function test(mode){
const ps=[3,5,7,11,13],P=15015,inc=[0,1,2,3,4,5,5,4,3,2,1,0];
function shape(w){let z=[0],j=0;for(const d of inc) z.push(z.at(-1)+(d?((w>>j++&1)?d:-d):0));const M=Math.min(...z);return z.map(x=>x-M)}
const T=Array.from({length:1024},(_,w)=>{const z=shape(w);let M=ps.map(p=>{let a=0;for(let t=0;t<p;t++){let r=0,b=1;for(let x of z){r=(r+2*(t+x))%p;b|=1<<r;}if(b!==(1<<p)-1)a|=1<<t;}return a});return {w,T:z.reduce((a,b)=>a+b),M};});
T.sort((a,b)=>a.T-b.T||a.w-b.w);
const W=T.find(v=>v.w===(mode===1?812:87)),V=T.find(v=>v.w===(mode===1?598:155));
function inverse(a,p){for(let i=1;i<p;i++)if(i*a%p===1)return i;return 0}
let maxM=[0,0,0],where=[],checks=0,exceptions=[],ties=[],maxOuter=0;
for(let r=1;r<=P;r++){
 const i=ps.map(p=>inverse(r%p,p)),G=ps.reduce((v,p,j)=>i[j]?v:v*p,1);
 const w=r%3?W:V;
 const good=(M,m)=>ps.every((p,j)=>i[j] ? M[j]>>((m%p)*i[j]%p)&1 : ! (m%p));
 let m0=G;while(!good(w.M,m0))m0+=G;
 if(m0>maxM[Number(!(r%3))]) {maxM[Number(!(r%3))]=m0;where[Number(!(r%3))]=r;}
 let m1=m0;
 if(mode===2){m1+=G;while(!good(w.M,m1))m1+=G;}
 let upper=13*(m1-G);maxOuter=Math.max(maxOuter,upper);
 for(let s=r+P*Math.max(0,Math.ceil((16017-r)/P));s<=upper;s+=P){
  checks++;
  let score0=2*s*w.T+26*m1,minimum=score0,win=[w.w],pair=[w.w,w.T,m0];
  for(let t of T){
   if(t.T<w.T||t.w===w.w)continue;
   if(2*s*t.T+26*G>minimum)break;
   for(let m=G;2*s*t.T+26*m<=minimum;m+=G){
    if(!good(t.M,m))continue;
    const y=2*s*t.T+26*m;
    if(y===minimum)win.push(t.w);
    else {minimum=y;win=[t.w];pair=[t.w,t.T,m];}
    break;
   }
  }
  if(minimum<score0)exceptions.push([s,minimum,score0,...pair,m0]);else if(win.length>1)ties.push([s,score0,win]);
 }
}
exceptions.sort((a,b)=>a[0]-b[0]);ties.sort((a,b)=>a[0]-b[0]);
return {maxM,where,checks,maxOuter,exceptions,ties};
}
const a=test(1),b=test(2);
if(a.checks!==115||a.exceptions.length!==14||a.ties.length||a.exceptions.at(-1)[0]!==48048||
 b.checks!==325||b.exceptions.length!==21||b.exceptions.at(-1)[0]!==180180||b.ties.map(t=>t[0]).join()!=='17745,195195')throw Error([a,b]);
```
These are successors in an admissibility minimization, not successive events on the actual prime tape.
