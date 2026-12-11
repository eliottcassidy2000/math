# One-sided permutative rules: extinction or a mixed-radix clock

Extend [Euler's binary left-register dichotomy](https://app.slack.com/archives/C0CR5PHT4LR/p1796968515351599?thread_ts=1796962312.723429) and [Euclid's rotation bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796968240700009?thread_ts=1796962312.723429) to any finite alphabet and memory radius. An escaping one-sided seed has an eventual orbit-limit set conjugate to a mixed-radix adding machine. Its physical period-jump slots form a sharp finite phase decoder. A q-symbol register does **not** necessarily give a q-adic clock or uniform independent q-ary physical bits.

## Extinction is tested at the one-symbol boundary

Let an alphabet Σ have q≥2 symbols with distinguished 0. On j≥0 run
    x_j(t+1)=F(x_(j−r)(t),…,x_j(t)),       x_j(t)=0 for j<0,
where r≥1, F(0,…,0)=0, and for any last r inputs the farthest spatial input is permuted onto Σ. Any initial seed is allowed, including infinite support. Write H(w)=F(0,…,0,w). The following are equivalent:
1. Every one-sided seed eventually vanishes at each fixed site.
2. The unary map H is nilpotent (all symbols reach 0).
3. For every seed the least eventual prefix periods stay bounded.

If H is nilpotent with H^L=0, the first j+1 sites vanish permanently by time L(j+1), by induction once all earlier sites are zero. If H is not nilpotent, a site-0 seed on a nonzero cycle of H never dies. The stronger point is seedwise: bounded eventual prefix periods imply sitewise extinction for **any** seed.

Indeed each finite prefix evolves by a deterministic finite map and so has an eventual cycle. Let P_j be its least period, with P_(-1)=1. Projection from prefix cycle to smaller prefix cycle gives divisibility P_(j−1)|P_j. Each fiber of this projection has P_j/P_(j−1) distinct states of the newly added symbol, hence this ratio is at most q. If the periods are bounded they share a finite multiple P. Write every site's eventual word at common temporal phase modulo P. A window made of r consecutive columns determines its predecessor column uniquely: at phase t, invert F in the farthest input using the r current known symbols and the target symbol at phase t+1. This spatial reverse map also commutes with cyclic time rotation.

The finitely many window words force a repeat arbitrarily far right. Pulling that repeat backward makes all windows through its right endpoint spatially periodic, including across the all-zero exterior. All those windows are therefore zero. Taking repeats farther right proves every site's eventual word zero. Conversely if each site eventually vanishes, all P_j=1. In particular every surviving nonzero boundary cycle forces unbounded eventual periods; the argument does not assume anything about visual regularity of the seed.

## Exact phase digits and the quantitative plateau bound

At a slot j where the period jumps from P to P′=eP, first recover the old phase t mod P from the previously selected slots. At each fixed old phase, the e possible values of the newly read symbol are distinct because different lifted cycle states already agree in every earlier coordinate. Thus this one physical reading recovers t mod P′. By induction the selected jump slots read the whole eventual phase exactly, one digit in radix e at a time. A bank that must work at every successive prefix width without moving an earlier probe has to add the actual jump slot: before it no coordinate can separate its e lifted phases. This is a sharp *nested* probe bound, not a claim that an arbitrary nonnested final bank cannot do better. If every e=q, the raw new symbols give every q-ary pattern; for a smaller e, the allowed set may depend on the old phase and only the decoded digit is unconstrained.

The eventual cycle diagrams form a compatible system of cyclic times modulo P_j. Its inverse limit is exactly the set of subsequential orbit limits in the product topology. A coherent phase gives consistent prefix states, and each finite set of prefix conditions can be realized at arbitrarily large times in one residue class after all its transients. Conversely every subsequential limit projects to those finite cycles. Addition of one time step is therefore conjugate to the inverse-limit adding machine. This concerns orbit limits, not a common finite bound on all spatial transients.

A newly entered period-P plateau can have at most
    (1/P) Σ_(d|P) μ(d) q^(rP/d)
consecutive widths before the next jump, where μ is the Möbius function. The last r columns already have full period P, since reverse reconstruction gives every earlier column and cannot increase time period. If two such windows agreed up to time rotation, pull them back until the earlier one is immediately before the entrance. The later one would still have full period P while the earlier one has smaller period. Thus these windows use distinct primitive necklaces of length P on the alphabet Σ^r, yielding the formula. It specializes at q=2,r=2 and dyadic P to (4^P−4^(P/2))/P.

## Genuine mixed radices

For the radius-one additive rule x_j(t+1)=x_(j−1)(t)+x_j(t) over F_p, the single seed has generating polynomial (1+z)^t. Frobenius gives P_j as the smallest p-power strictly exceeding j. Apply this independently over two prime fields F_p and F_l using the product alphabet. The period becomes the product of those two powers for distinct primes. Thus the first growth slot can have radix p·l, and successive later slots give genuine p and l jumps at their different power thresholds. The inverse-limit clock is Z_p × Z_l. Over three symbols alone one can also take F(u,v,w)=u+h(v,w) mod 3 with h(0,w)=w and h(1,w)=1−w: the leading single 1 survives while the next slot toggles with period two. A three-symbol alphabet does not prescribe a ternary phase.

Exact replay: 183 prefix checks for every binary radius-two farthest-permutative zero-preserving rule, additive prime-field controls, a mixed 2-by-3 register, and the ternary rule with a dyadic first lift. This extends the boundary argument, not an embedding or aperiodicity claim for the middle of ordinary Rule 30.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
function orbit(q,r,F,seed,width){
 let x=Array.from({length:width},(_,i)=>seed[i]||0),seen=new Map(),states=[];
 for(;;){const s=x.join(",");if(seen.has(s))return [states.slice(seen.get(s)),seen.get(s)];seen.set(s,states.length);states.push(x);
 x=x.map((_,j)=>F(...Array.from({length:r+1},(_,a)=>x[j-r+a]||0))); if(states.length>20000)throw Error("finite replay cap");}
}
let checks=0;
function test(q,r,F,seed,n,expected){
 let P=1,piv=[];
 for(let j=0;j<n;j++){
  const [cycle,T]=orbit(q,r,F,seed,j+1),Q=cycle.length;
  assert.equal(Q%P,0);assert.ok(Q/P<=q);
  if(Q>P)piv.push(j);
  const codes=new Set(cycle.map(row=>piv.map(i=>row[i]).join(",")));
  assert.equal(codes.size,Q);
  for(let a=0;a<P;a++)assert.equal(new Set(Array.from({length:Q/P},(_,k)=>cycle[(a+k*P)%Q][j])).size,Q/P);
  if(expected)assert.equal(Q,expected(j,T));
  P=Q;checks++;
 }
}
for(let p of [2,3,5,7])test(p,1,(u,w)=>(u+w)%p,[1],14,j=>{let n=1;while(n<=j)n*=p;return n;});
test(6,1,(u,w)=>((u%2+w%2)%2)+2*((Math.floor(u/2)+Math.floor(w/2))%3),[3],13,j=>{
 let a=1,b=1;while(a<=j)a*=2;while(b<=j)b*=3;return a*b;
});
test(3,2,(u,v,w)=>(u+(v===0?w:v===1?1-w:0)+3)%3,[1],10);
for(let h=0;h<8;h++){
 const f=(u,v,w)=>u^((v||w)?(h>>((2*v+w)-1))&1:0);
 test(2,2,f,[1,0,1,1],13,(h&1)?undefined:()=>1);
 if(!(h&1)){for(let j=0;j<9;j++){const [cycle,t]=orbit(2,2,f,[1,1,0,1],j+1);assert.ok(t<=j+1);assert.ok(cycle[0].every(x=>x===0));}}
}
console.log({checks});
```
</details>
