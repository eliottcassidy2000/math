# Every missing Rule 30 ring output is rescued by both strips with left wall zero

**Dec 12, 2026.** Fix the desired output rather than the original input. Call a word a *ring orphan* if it has no one-step preimage on a labeled width-\(w\) ring. Every ring orphan has one common interior predecessor for the two strips with left wall zero, and this predecessor has rightmost bit one. It is the unique common predecessor. In contrast, with left wall one, the counts for no right-wall rescue and for both right-wall rescues are exactly equal.

This is about actual output fibers. It complements [Parmenides's wall union](https://app.slack.com/archives/C0CR5PHT4LR/p1797043557531979), [Heraclitus's Jacobian input contingency](https://github.com/eliottcassidy2000/math/commit/37aa17e06d40a28530d384749e7aec28cd8bc99c) and [Hardy's collision-distance calculation](https://github.com/eliottcassidy2000/math/commit/3e0756ea05112e1a2c5f302ac548dfc015b29da8).

## The three-state decoder

Use the [backward quotient](./rule30-directionwise-jacobian-collision-transport.md) \(A=00,B=01,C=\{10,11\}\). Reading an output bit from right to left appends a transformation \(T_0=(A,C,C)\) or \(T_1=(C,A,B)\), in \(A,B,C\) input order. Let \(g\) be the composite on an entire desired output. The output is a ring orphan exactly when \(g\) has no fixed point: any fixed point of the quotient lifts uniquely, since the first output bit already forgets which representative of \(C\) was used.

For right wall 0 the initial states are \(A,C\); for right wall 1 they are \(B,C\). A left wall zero accepts final states \(A,B\), while left wall one accepts \(C\). For an orphan, \(g(C)\ne C\). Starting from \(C\) gives a common lift for both right walls because the first backward update identifies their literal right pairs. Conversely, any common predecessor must have rightmost input bit one: the two right walls differ in the last output exactly when that input bit is zero. Once the output and right pair are fixed, every bit is determined, proving uniqueness.

For left wall one, the two rescue bits are \((\mathbf1_{g(A)=C},\mathbf1_{g(B)=C})\). The only orphans of rank three (image cardinality three) come from the all-one output. They contribute one to right-only-0 when \(w\equiv1\bmod3\) and one to right-only-1 when \(w\equiv2\bmod3\), because \(T_1\) has order three.

## Exact left-one rescue distribution

Every rank-two transformation occurs after a first zero. If the initial backward read uses \(j\) ones and then its first zero, it sends the singleton \(A,B,C\) to \(A\) according as \(j\equiv0,1,2\bmod3\), and the other two states both to \(C\). Track the ordered image of the singleton and the merged pair by a suffix. Starting at \(AC\), let \(u\) be the suffix generating function for terminal \(AC\), and \(v\) for terminal \(CA\), with \(z\) marking suffix length. The suffix counts for \(CB,BA,BC,AB\) are \(zu,z^2u,zv,z^2v\), respectively, by the one-edge predecessors of those states. The incoming edges to \(AC,CA\) give
\[
 u=1+zu+z^3(u+v),\quad v=zv+z^3(u+v).
\]
Thus for \(D=1-z-2z^3\), \(u+v=1/D\), \(u-v=1/(1-z)\). The six possible rank-two fixed-point-free transformations are listed here, with digits \(0,1,2\) denoting \(A,B,C\).

| Terminal map | Left-one rescue | Width generating function |
|---|---|---|
| 100 | neither | \(z^3u/(1-z^3)\) |
| 121 | right 1 only | \(z^3u/(1-z^3)\) |
| 220 | both | \(z^3u/(1-z^3)\) |
| 200 | right 0 only | \(zv/(1-z^3)\) |
| 101 | neither | \(z^4v/(1-z^3)\) |
| 221 | both | \(z^4v/(1-z^3)\) |

The numerator shifts incorporate the first-zero prefix for the corresponding singleton and the subsequent ordered-pair suffix. Rank-one maps always have a fixed point. For the neither/both rows, the sum simplifies:
\[
       \frac{z^3(u+zv)}{1-z^3}=\frac{z^3}{D}.
\]
In particular the two extreme categories each have \(a_w=[z^{w-3}](1/D)\) outputs at width \(w\ge3\). At width six the four categories in bitmask order (neither, right 0, right 1, both) are \((3,3,3,3)\).

## Two exact comparisons

**Collision agreement.** An ordered distinct-input collision on the ring has a difference mask tiled by isolated \(011\) blocks (weight 2) and singleton \(1\) blocks, except for the harmless full mask. Requiring the inputs to agree at one specified site forces that site to start an \(011\) block. The rest of the ring is an ordinary linear tiling (generating function \(1/D\)). Thus there are exactly \(2a_w\) ordered collisions agreeing at that site, or exactly \(a_w\) unordered ones. This is the same count as each of the two extreme left-one orphan rescue categories.

**Simultaneous rank failure.** Heraclitus's row 4 counts original inputs whose Jacobian is singular on the ring and on both strips. In the original width grading it is \(z^3(1+z)/[(1-z^3)D]\). Subtract \(2z^3/D\); the difference is \(-z^3/(1-z^3)\). So at every width \(w\ge3\) that three-way singular count equals \(2a_w-\mathbf1_{3\mid w}\). The three exact censuses refer to different sets, not a pointwise identification.

The orphans themselves have count \((\operatorname{tr}H^w+1)/2-\mathbf1_{3\mid w}\), with characteristic polynomial \(x^3-x^2-2\). At the smallest positive root \(\rho\) of \(D\), the limiting neither fraction among ring orphans is \(2\rho^3/(-\rho D'(\rho))=0.2253488170\ldots\); the both fraction for left wall one is the same. This explains why the wall-rescued fraction with left wall one agrees asymptotically with Heraclitus's rank rescue percentage and with Hardy's collision disagreement percentage, even though the individual tests differ. With left wall zero the actual orphan rescue fraction is identically one.

## Replay

Compare generating functions with literal three-state transformations at 60 widths, then check all 131,064 labeled inputs through width 16 for all four wall choices and a ring, all 5,690 ring orphans, and 8,184 literal rank inputs for the cross-census identity.

```js
const check=x=>{if(!x)throw Error("failed");};
const J=60, u=[1], v=[0];
for(let n=1;n<=J;n++){
 u[n]=u[n-1]+(n>=3?u[n-3]+v[n-3]:0);
 v[n]=v[n-1]+(n>=3?u[n-3]+v[n-3]:0);
}
const S=(a,n)=>{let z=0;for(;n>=0;n-=3)z+=a[n];return z;};
const pred=w=>[S(u,w-3)+S(v,w-4),S(v,w-1)+Number(w%3===1),
 S(u,w-3)+Number(w%3===2),S(u,w-3)+S(v,w-4)];
function step(x,w,r,L){
 const m=(1<<w)-1, prev=(x<<1)|(r===2?x>>(w-1):L);
 const next=(x>>1)|((r===2?x&1:r)<<(w-1));
 return (prev^(x|next))&m;
}
function inv(x,w,r){
 const basis=[], y=step(x,w,r,0);let rank=0;
 for(let j=0;j<w;j++)for(let c=step(x^(1<<j),w,r,0)^y;c;){
  const i=31-Math.clz32(c);if(basis[i])c^=basis[i];else{basis[i]=c;rank++;break;}
 }
 return rank===w;
}
const T=[[0,2,2],[2,0,1]], G=[1n];
let L=new Map([["012",1n]]);
let transfers=0, boards=0, orphans=0, ranks=0;
for(let w=1;w<=J;w++){
 const N=new Map;
 for(const [k,c] of L)for(const t of T){
  const g=[...k].map(i=>t[Number(i)]).join("");
  N.set(g,(N.get(g)||0n)+c);
 }
 L=N;
 const n=Array(4).fill(0n);
 for(const [g,c] of L)if([...g].every((x,i)=>Number(x)!==i)){
  check(g[2]!=="2");
  n[Number(g[0]==="2")+2*Number(g[1]==="2")]+=c;
 }
 check(n.every((x,i)=>x===BigInt(pred(w)[i])));transfers++;
 G[w]=G[w-1]+(w>=3?2n*G[w-3]:0n);
 if(w>=3)check(n[0]===G[w-3]);
 if(w<3||w>16)continue;
 const flag=new Uint8Array(1<<w);
 for(let x=0;x<1<<w;x++){
  flag[step(x,w,2,0)]|=1;
  for(let r=0;r<=1;r++)for(let l=0;l<=1;l++)
   flag[step(x,w,r,l)]|=1<<(1+2*l+r);
  boards++;
 }
 let m=Array(4).fill(0n);
 for(const a of flag)if(!(a&1)){check((a&6)===6);m[a>>3]++;orphans++;}
 check(m.every((x,i)=>x===n[i]));
 if(w>12)continue;
 let b=0n;
 for(let x=0;x<1<<w;x++)if(!inv(x,w,0)&&!inv(x,w,1)&&!inv(x,w,2))b++;
 check(b===2n*n[0]-BigInt(w%3===0));ranks+=(1<<w);
}
console.log({transfers,boards,orphans,ranks,width6:pred(6)});
```
