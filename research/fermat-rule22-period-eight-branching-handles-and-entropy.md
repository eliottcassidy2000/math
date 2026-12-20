# Rule 22: exponentially many rooted handles, one robust tile

For Exactly 1 (Rule 22, EDD0), [Gravner and Griffeath](https://math.ucdavis.edu/~gravner/edge/rpsrev2.pdf#page=19) report a temporal-eight robust tile with spatial period 104. The forward certificate below finds a branching component that yields uncountably many rooted time-eight periodic configurations. An exit from that component yields exponentially many distinct finite rooted handles leading to the *same* 104-column robust tile. This does not settle whether EDD0 has infinitely many robust **tiles** (their Problem 1).

## Forward graph

In the moving left frame put site 0 at 1 and all negative sites at 0. A column is a time word with time 0 in the low bit. From a pair (a,b) of complete P-periodic columns, try both initial bits of c, run P forward steps using the Exactly-1 rule on a(t), b(t), c(t), and allow (a,b) to (b,c) only if c returns. The initial pair is (all zero, all one). By induction infinite walks from it are exactly the rooted configurations periodic in time with period dividing P. This is construction of revisiting mathematical configurations, not recovery of hidden states of a deployed system.

At P=8 there are 599 reachable states and two strongly connected components containing cycles. The 104-state component is a cycle with no outgoing alternatives anywhere. Its first reachable state is at minimum graph distance 36 from the root pair. The other component has 188 states and 208 internal edges. At P=1,2,4 the graphs have 1,7,39 states respectively and no cycle, so the infinite P=8 walks have exact temporal period eight.

## Two loops and a closed-tail exit

The branching pair (80,0) is 11 steps from the root. It has two distinct 24-step returns, here in appended-column bytes:
```
 96 191 170  42  3  50 34 32  60  40 40 0 207 117 85 64 102  68 68  0 120  80 80 0
159 234 170 128 204 136 136 0 240 160 160 0 192 127 85 84  6 100 68 64 120  80 80 0
```
There is also a 37-step path from (80,0) to the 104-cycle state numbered 24148 (pair encoded with the first column in the high byte). Choose any n returns and then take the fixed exit. The 2^n distinct rooted handles differ in their actual starting configuration, because the departures start with even and odd bytes respectively. Time translation identifies at most eight of these configurations. If instead one stays in the two loops forever, independently choosing each return, there are uncountably many rooted configurations with temporal period eight, most without spatially periodic tails. None of the indefinitely looping configurations is robust: arbitrarily far out, an alternative periodic walk agrees with the entire preceding prefix and differs forever at the first divergent column on times divisible by eight.

Each step of the closed 104-cycle has a time when the two preceding columns are both 1: without that case every gate is a flip or identity and its return cannot have one fixed point. Once the preceding two columns are stabilized under any perturbation beyond the handle, such a phase fixes the next within eight more ticks. Induction gives positive speed in the moving frame. In fact any infinite walk that never enters the 104-cycle must eventually stay in the 188-state component and meet infinitely many two-option states, for otherwise the forced edges would contain a distinct all-forced cycle. Each two-option state gives a second time-periodic column. Even if that choice doesn't continue periodically forever, its first divergent column stays different at time multiples of eight, since updates in that column depend only on the unchanged earlier prefix. Thus the robust full-period-eight tails are precisely the walks that eventually enter the closed cycle.

## Width growth

For paths that can extend infinitely, the per-column exponential width growth factor is the Perron radius of the 188-state adjacency matrix. The closed cycle has radius one and the remaining acyclic vertices do not contribute a larger rate. The replay below brackets the radius between **1.11813015 and 1.11813016** by a positive-vector test. Floating iteration proposes weights, but the final componentwise inequalities are checked in exact integers.

```js
function build(P){const top=(1<<P)-1,root=top,Q=[root],D=new Map([[root,0]]),G=new Map();for(const u of Q){const a=u>>>P,b=u&top,ns=[];for(let h=0;h<2;h++){let z=h,v=0;for(let t=0;t<P;t++){v|=z<<t;z=+(((a>>t&1)+(b>>t&1)+z)===1)}if(z!==h)continue;const w=(b<<P)|v;ns.push(w);if(!D.has(w)){D.set(w,D.get(u)+1);Q.push(w)}}G.set(u,ns)}return{G,D,Q,root}}
function groups({G,Q}){let seen=new Set(),o=[],ret=[],R=new Map(Q.map(v=>[v,[]]));for(let v of Q)for(let u of G.get(v))R.get(u).push(v);for(const r of Q){if(seen.has(r))continue;const st=[[r,0]];seen.add(r);while(st.length){let v=st.at(-1),ns=G.get(v[0]);if(v[1]===ns.length){o.push(v[0]);st.pop();continue}let u=ns[v[1]++];if(!seen.has(u)){seen.add(u);st.push([u,0])}}}seen=new Set();for(const r of o.reverse()){if(seen.has(r))continue;const comp=[r];seen.add(r);for(let i=0;i<comp.length;i++)for(const u of R.get(comp[i]))if(!seen.has(u)){seen.add(u);comp.push(u)}if(comp.length>1||G.get(r).includes(r))ret.push(comp)}return ret}
function path(G,a,b,S){let Q=[a],D=new Map([[a,null]]);for(let u of Q){if(u===b){let w=[];while(u!==null){w.push(u);u=D.get(u)}return w.reverse()}for(let y of G.get(u))if((!S||S.has(y))&&!D.has(y)){D.set(y,u);Q.push(y)}}}

for(const [P,N] of [[1,1],[2,7],[4,39],[8,599]]) {
  const g=build(P), C=groups(g), check=x=>{if(!x)throw Error("certificate failed")};
  check(g.Q.length===N);
  if(P<8){check(C.length===0);continue}
  const split=C.find(c=>c.length===188), forced=C.find(c=>c.length===104);
  check(C.length===2 && forced.every(v=>g.G.get(v).length===1));
  check(Math.min(...forced.map(v=>g.D.get(v)))===36);
  const S=new Set(split), v=20480;
  const there=path(g.G,g.root,v), out=path(g.G,v,24148);
  const L=g.G.get(v).filter(w=>S.has(w)).map(w=>path(g.G,w,v,S));
  check(there.length===12 && out.length===38 && forced.includes(24148));
  check(L.length===2 && L.every(w=>w.length===24));
  let a=new Map(split.map(v=>[v,1]));
  for(let i=0;i<4000;i++) {
    const b=new Map(split.map(v=>[v,a.get(v)+g.G.get(v).filter(w=>S.has(w)).reduce((s,w)=>s+a.get(w),0)]));
    const m=Math.max(...b.values());
    a=new Map(split.map(v=>[v,b.get(v)/m]));
  }
  const z=new Map(split.map(v=>[v,BigInt(Math.round(a.get(v)*1e10))]));
  for (const v of split) {
    const w=g.G.get(v).filter(x=>S.has(x)).reduce((s,x)=>s+z.get(x),0n);
    check(z.get(v)>0n && 111813015n*z.get(v)<100000000n*w && 100000000n*w<111813016n*z.get(v));
  }
}

```
