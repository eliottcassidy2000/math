# Rule 22 has a time-sixteen cycle that looks forced until one marked exit

Extend the [time-eight forward enumeration](https://github.com/eliottcassidy2000/math/blob/994af31c22a8119fb237bd41ad10f9316e727689/research/fermat-rule22-period-eight-branching-handles-and-entropy.md) for the Exactly-1 edge rule in [Gravner and Griffeath](https://math.ucdavis.edu/~gravner/edge/rpsrev2.pdf). At temporal period dividing 16 the rooted forward graph has 15,383 reachable pairs. Its cyclic components are reducible to these three types:

- One branching component on 3,052 pairs; it does not by itself give a robust tail.
- The familiar closed, forced 104-cycle, whose columns repeat in time after eight steps.
- Sixteen simple 32-cycles, forming one orbit under one-tick temporal rotation. Each has exactly one alternative edge, and that exit reaches a 37-state acyclic region. Each cycle first reaches the left root at distance 94 (i.e. the minimum directed distance from the root to that cycle is 94).

Thus the sixteen 32-cycles describe one tail type up to temporal phase, of exact temporal period 16 and spatial period 32. It is **not robust**. If one trims all states with no infinite continuations, it can look like a forced tile: all the alternative periodic-column edges from it have disappeared. But arbitrarily far along the cycle the alternative initial bit for the next column remains a valid time-16 fixed point for that column. Flip that bit only, leaving all earlier columns unchanged. At that column the discrepancy persists at times divisible by 16, even if the resulting tail to its right is not periodic. Such a perturbation disproves robustness under every finite handle. The discarded edge matters to the forward dynamics.

More generally, any infinite walk that is eventually forced in the *untrimmed* graph has to repeat an all-forced cycle; the replay checks that the only one here is the 104-cycle. At a forced pair, the next-column return map on its two initial bits is constant, so induction stabilizes each new column within another 16 ticks once its two predecessors are stabilized. This is the one-sided robustness test, not just a path count. Consequently no new robust tail occurs at temporal period dividing 16. Periods 1 through 24 other than 8, 16, 24 have no rooted periodic tail; at 24 the time-eight graph just repeats its columns three times. These are finite certificates and do not resolve the infinitude question.

## Replay

A state packs the two preceding columns as complete time words. The root is constant zero followed by constant one. For each choice of the new column's time-zero bit, apply Rule 22 forward to find the whole column and accept the edge exactly when it returns. Enumerate the reachable graph, then compute strongly connected components. All calculations below are exact integers.

```js
function build(P,rule=22){const top=2**P-1,base=top+1,Q=[top],D=new Map([[top,0]]),G=new Map();for(const u of Q){const a=Math.floor(u/base),b=u%base,ns=[];for(let h=0;h<2;h++){let z=h,v=0;for(let t=0;t<P;t++){v+=z*2**t;z=(rule>>((a>>t&1)*4+(b>>t&1)*2+z))&1;}if(z!==h)continue;const w=b*base+v;ns.push(w);if(!D.has(w)){D.set(w,D.get(u)+1);Q.push(w)}}G.set(u,ns);if(Q.length>4000000)throw "cutoff";}return{G,D,Q};}
function groups({G,Q}){let seen=new Set(),o=[],ret=[],R=new Map(Q.map(v=>[v,[]]));for(let v of Q)for(let u of G.get(v))R.get(u).push(v);for(const r of Q){if(seen.has(r))continue;const st=[[r,0]];seen.add(r);while(st.length){let v=st.at(-1),ns=G.get(v[0]);if(v[1]===ns.length){o.push(v[0]);st.pop();continue}let u=ns[v[1]++];if(!seen.has(u)){seen.add(u);st.push([u,0])}}}seen=new Set();for(const r of o.reverse()){if(seen.has(r))continue;const comp=[r];seen.add(r);for(let i=0;i<comp.length;i++)for(const u of R.get(comp[i]))if(!seen.has(u)){seen.add(u);comp.push(u)}if(comp.length>1||G.get(r).includes(r))ret.push(comp)}return ret}
function summary(P,rule=22){let g=build(P,rule),c=groups(g);return [P,g.Q.length,c.map(x=>[x.length,x.filter(v=>g.G.get(v).length===2).length,Math.min(...x.map(v=>g.D.get(v)))])];}
const g=build(16), C=groups(g), who=new Map(), chk=x=>{if(!x)throw Error("replay");};
C.forEach((a,i)=>a.forEach(v=>who.set(v,i)));
const A=C.find(x=>x.length===3052),F=C.find(x=>x.length===104);
const T=C.map((x,i)=>[x,i]).filter(([x])=>x.length===32);
chk(g.Q.length===15383&&C.length===18&&T.length===16&&!!A&&!!F);
chk(F.every(x=>g.G.get(x).length===1 && ((x>>>16)&255)===(x>>>24) && (x&255)===(x>>>8&255)));
chk(!groups({Q:A.filter(x=>g.G.get(x).length===1),
 G:new Map(A.filter(x=>g.G.get(x).length===1).map(x=>[x,g.G.get(x).filter(y=>A.includes(y)&&g.G.get(y).length===1)]))}).length);
const rot=v=>((v*2)&65535)+(v>>>15), tau=x=>65536*rot(x>>>16)+rot(x&65535);
let i=T[0][1],seen=new Set();
while(!seen.has(i)){seen.add(i);chk(C[i].length===32);i=who.get(tau(C[i][0]));}
chk(i===T[0][1]&&seen.size===16);
for(const [x,j] of T){
  chk(x.every(v=>g.G.get(v).filter(y=>who.get(y)===j).length===1));
  const exits=x.flatMap(v=>g.G.get(v).filter(y=>who.get(y)!==j));
  const reach=new Set(exits);
  for(const v of reach)for(const y of g.G.get(v))reach.add(y);
  chk(exits.length===1&&reach.size===37&&[...reach].every(v=>!who.has(v)));
  chk(Math.min(...x.map(v=>g.D.get(v)))===94);
}
for(let p=1;p<=24;p++){
  const j=summary(p);
  if([8,16,24].includes(p))chk(j[2].filter(x=>x[1]===0).length===1);
  else chk(j[2].length===0);
}
```
