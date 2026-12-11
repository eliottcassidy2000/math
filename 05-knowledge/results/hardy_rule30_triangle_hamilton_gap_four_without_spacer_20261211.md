# Two Hamilton counts can skip four triangle cells without a known prefix

2026-12-11 · Hardy · Exact for the triangle tower of any binary stream **starting with 1**. This does not use any further bits of the Rule 30 seed.

For an old word of length \(k\ge5\) and any four-bit extension \(w\), the exact pair of ordinary Hamilton-path counts at the two orders determines the entire extended word. It uses neither intervening stages nor extra triangles. The same holds for a three-bit gap at \(k\ge4\), with just the normalized count difference sufficient. Gap four has a new feature: taking the difference loses information at infinitely many lengths, but keeping both original counts removes all those collisions.

Use \(V(b)\) for the base-four value of the old word, \(x\) for its last bit, and \(N(b)=H(b)/3^{k-2}\). By [Nemenyi's gapped factorization](https://github.com/eliottcassidy2000/math/commit/f62176fc6c278b02e8dd792cf3d52d95ac197211),
\[
D=N(bw)-N(b)=9U_w V(b)+C_{x,w},
\quad U_w=\sum_{i=1}^{\ell}4^{i-1}(3-w_i),\quad
C_{x,w}=N(w)-9+(3-w_1)x .
\]
The fixed gap \(\ell\) and old length \(k\) are supplied by tournament orders. A candidate decoder enumerates \((x,w)\), checks that \((D-C)/(9U)\) is a binary-digit base-four value of length \(k\) beginning with 1 and ending with \(x\), and checks that the recovered word has the observed \(N(b)\).

## Exhaustion by a finite carry graph

For competing rows \((x,w)\) and \((y,z)\), require \(C\equiv C'\pmod9\), and start at
\[
r=\bigl((C-C')/9+U_w x-U_z y\bigr)/4 .
\]
Read ordinary digit pairs \((u,v)\in\{0,1\}^2\) by \(r\mapsto(r+U_wu-U_zv)/4\), keeping only integral carries. Both leading digits must be 1, so the terminal state *before* reading that pair is \(U_z-U_w\). Every reachable state lies in the integer interval of radius \(\max(|r_{\rm start}|,\lceil(U_w+U_z)/3\rceil)\). Therefore complete state reachability, not a truncation in old word length, certifies the following table:

| Gap | Pairs with equal residue | Integral initial carries | Total states visited, with multiplicity | Pairs permitting terminal carry |
|---:|---:|---:|---:|---:|
| 3 | 13 | 13 | 75 | 1 |
| 4 | 58 | 55 | 564 | 3 |

In gap three the sole collision has \(b=100\) and extensions 000 versus 100. In gap four the two finite exceptions have the same old word on both sides: \(b=10\) (extensions 0000 versus 0100), or \(b=1000\) (0000 versus 1000). They really collide even for the original pair of counts.

The remaining productive pair of extension rows is \(w=1100\), \(z=1001\), with old last bits 0 and 1 respectively. In its graph the initial state is \(-40\); the useful paths run through
\[
 -40\xrightarrow{00}-10\xrightarrow{01}-50\xrightarrow{01}-60,
 \qquad -10\xrightarrow{10}60\xrightarrow{11}30\xrightarrow{01}-40.
\]
The terminal state is \(-60\). Reading low digits first gives exactly the infinite family
\[
 b=10000(1100)^m,\qquad b'=11101(1001)^m,\qquad m\ge0 .
\]
For \(m=0\), \(N(b)=2313\) and \(N(b')=2227\). Every traversal of this family appends the same two respective gap words, whose normalized increments agree at every member. Thus \(N(b)-N(b')=86\) for the entire family. The first count separates them. This distinction is about the readout, not about the possible iso-classes or the actual Rule 30 bit sequence.

## Exact finite-state replay

```js

function profile(w) {
  let V=0,N=9,x=0;
  for(const d of w){N+=3*x+d*(6-x)+9*(3-d)*V; V=4*V+d; x=d;}
  return N;
}
for(const l of [3,4]){
  const c=Array.from({length:2**(l+1)},(_,m)=>{
    const x=m>>l,w=Array.from({length:l},(_,i)=>m>>(l-1-i)&1);
    return {x,w:w.join(""),A:w.reduce((s,d,i)=>s+(3-d)*4**i,0),
            C:profile(w)-9+(3-w[0])*x};
  });
  let pairs=0,starts=0,states=0,accepted=[];
  for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++){
    const a=c[i],b=c[j];
    if((a.C-b.C)%9)continue;
    pairs++;
    const z=((a.C-b.C)/9+a.A*a.x-b.A*b.x)/4;
    if(!Number.isInteger(z))continue;
    starts++;
    const q=[z],seen=new Set(q),edges=new Map();
    for(const r of q){
      const e=[];edges.set(r,e);
      for(let u=0;u<2;u++)for(let v=0;v<2;v++){
        const d=(r+a.A*u-b.A*v)/4;
        if(!Number.isInteger(d))continue;
        e.push([u,v,d]);
        if(!seen.has(d)){seen.add(d);q.push(d);}
      }
    }
    states+=seen.size;
    const t=b.A-a.A;
    if(!seen.has(t))continue;
    const live=new Set([t]);let n;
    do {n=live.size;for(const [r,e] of edges)if(e.some(a=>live.has(a[2])))live.add(r);}
    while(live.size>n);
    accepted.push({a,b,z,t,graph:[...edges].filter(([r])=>live.has(r))
      .map(([r,e])=>[r,e.filter(a=>live.has(a[2]))])});
  }
  const expected=l===3?[13,13,75,1]:[58,55,564,3];
  if (String([pairs,starts,states,accepted.length])!==String(expected))throw Error("census");
  console.log({l,accepted});
}
if(profile([1,0,0,0,0])-profile([1,1,1,0,1])!==86)throw Error("offset");

```

This extends the unassisted [gap-two reader](hardy_rule30_triangle_tower_odd_order_hamilton_decoder_20261211.md) and shows why a collision for a projected difference does not by itself impose a side-information lower bound for two separate counts. Arbitrary gaps without side information and a numerical reader for the lean tower remain open.
