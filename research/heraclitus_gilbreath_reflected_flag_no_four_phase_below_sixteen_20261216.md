# A reflected Gilbreath lift below 16 cannot settle into four phases

The [bounded height-16 reflected construction](https://github.com/eliottcassidy2000/math/blob/842b7f1b2beedfd77dcf7e75630b2729a0089cef/research/weil-gilbreath-reflected-flag-bounded-sixteen-lift.md) uses an eventually four-periodic leading strip. Caps 14 and 15 were not excluded by the [finite-width search](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md). They cannot use that temporal pattern: **in any lift of the reflected parity lineage at cap at most 15, the first six columns cannot repeat even one consecutive block of four rows** (when those columns exist). In particular the first six columns cannot each be eventually period four, even with different starting times. This is not a general exclusion of caps 14 or 15.

## Column graph rather than reverse-row width

Use the original left-to-right coordinates, with the reflected parity triple following \(001,111,101,011\) at phases \(0,1,2,3\). For the first three integer values \(u_t,v_t,w_t\), a transition starts with nonnegative \(u_{t+1}\), and \(v_{t+1}-u_{t+1}\) has absolute value \(u_t\), positive if \(u_t\) is odd; the next comparison likewise has absolute value \(v_t\), positive if odd. The third entry \(w_t\) is always odd, hence the first even padding entry at phase \(t+1\) is forced to be \(w_{t+1}+w_t\).

If a padding column has four-phase vector \(a\), the next column's entry at phase \(t\) must be one of \(a_t+a_{t-1},a_t-a_{t-1}\). This is exactly the absolute-difference equation between the two even columns, including its orientation in time; either entry has to be in \([0,B]\). Thus a proposed four-row repetition through six columns is a cycle of the three-value suffix, followed by a path of **three padding vectors**. The closing phase uses the interface from the first block to its repeated copy, so two consecutive identical four-row blocks in the first six columns supply all the necessary equalities. This argument also covers pointwise eventual periods without a global simultaneous starting time.

At cap 15 the exact enumeration gives 44 phase-zero suffix cycles, 22 distinct initial padding vectors, and 38 distinct reachable padding states. No path supplies a third padding column. Cap 14 gives the same counts. At cap 16 there are 74 suffix cycles, but only one phase-zero suffix cycle admits a third padding column: \((0,0,1),(1,1,1),(1,2,3),(0,1,3)\), exactly the integer boundary of the known construction. Its padding phases continue indefinitely by the published XOR tail. This is uniqueness of the compatible periodic **three-value boundary**, not of the transient, or of the whole lift. The count conditions on the parity phases and doesn't force a cycle to come from a given exact depth-zero row.

## Exact replay (no floating point)

~~~js
const tupleKey = a => a.join(",");
const parity = [0,1,1,0];
function check(B) {
  const first = new Set(), visited = new Set(), passes = new Set();
  let cycles = 0;
  const steps = (q,t) => {
    const out=[];
    for(let x=parity[t];x<=B;x+=2)
      for(const y of q[0]&&!(q[0]&1)?[x+q[0],x-q[0]]:[x+q[0]])
        if(y>=0&&y<=B) for(const z of q[1]&&!(q[1]&1)?[y+q[1],y-q[1]]:[y+q[1]])
          if(z>=0&&z<=B&&z+q[2]<=B) out.push([x,y,z]);
    return out;
  };
  function columns(e,d) {
    visited.add(tupleKey(e));
    if(d===3) return true;
    let found=false;
    const opts=e.map((v,t)=>[...new Set([v+e[(t+3)%4],v-e[(t+3)%4]])]
      .filter(x=>x>=0&&x<=B));
    for(const a of opts[0])for(const b of opts[1])for(const c of opts[2])for(const f of opts[3])
      if(columns([a,b,c,f],d+1)) found=true;
    return found;
  }
  for(let x=0;x<=B;x+=2)for(let y=0;y<=B;y+=2)for(let z=1;z<=B;z+=2) {
    const a=[x,y,z];
    for(const b of steps(a,1))for(const c of steps(b,2))for(const d of steps(c,3)) {
      if(!steps(d,0).some(q=>tupleKey(q)===tupleKey(a)))continue;
      cycles++;
      const p=[a,b,c,d],e=p.map((q,t)=>q[2]+p[(t+3)%4][2]);
      first.add(tupleKey(e));
      if(columns(e,1))passes.add(p.map(tupleKey).join(";"));
    }
  }
  return [B,cycles,first.size,visited.size,[...passes]];
}
console.log(check(14),check(15),check(16));
~~~

A repeated *frontier set* in the width-truncated search would not contradict this: a set can cycle without any trajectory repeating after just four steps. The theorem is about repetition on one actual integer lift, not the prime wall or even existence of a non-four-periodic bounded reflected lift.
