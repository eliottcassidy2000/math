# Two-source fourth-bit repair at the penultimate sign

At dyadic width P>=8 with sole negative reference (P−2,0), exactly **two** distinct later gates suffice for full mixed rank when all earlier masks must be two-source. If those two gates are instead toggled **together in one common setting**, then the sharp physical cost is **two gates for P>=32, three for P=8,16**. This is distinct from the [two-gate common setting with unrestricted earlier masks](https://github.com/eliottcassidy2000/math/blob/ce42828e9d8aad289edd65846848cfcc0c9835ae/research/gilbreath-folded-later-witness-four-read-bank.md), which already works at width 16. It also contrasts with the [three-witness separate-menu lower bound at the positive and blind-seam references](https://github.com/eliottcassidy2000/math/blob/7225d8ffd75580a226a9f3b0663ee67be53e86c3/research/gilbreath-three-reusable-later-gates-two-source-exact.md).

An earlier edge i—(i+u) has u a power of two, i&u≠0, and is bridged to later (w,j) iff w>u and i−j is a submask of w−u. A later gate is active if the unsigned valuation-one bit XOR the boundary Lucas bit is one. For a common setting, take the symmetric difference of the individual edge sets: terms involving the earlier gate and two or more later gates vanish mod 16 because the last edited gate contributes an even downstream count and the interaction includes at least three powers of two. This justification works for later gates at different heights. Connectedness is exactly full even-interior rank.

## Separate witnesses

A single witness seeing source 1 must have column 1; to see P−2 it must have reflected column 1. Thus it would be (P−3,1), which is inactive at the penultimate sign. Every odd w=3 mod 4 on column 1 is active, and so is its reflection: the unsigned count is P−1−w, divisible by four, and the negative reference flips the activation since both boundary columns are submasks of P−2−w.

Choose (H−1,1) and its reflection, H=P/2. The left witness contains all edges x—(x+u) for 1<=x<H with u the least set bit of x: x−1 is a submask of H−1−u. These edges connect 1,…,H by repeated addition of the least set bit. The reflected tree connects H−1,…,P−2. This proves the separate case. Their common setting loses the shared central edge, which is why the next construction uses unequal heights.

## A full two-gate common setting with two-source earlier masks

Write P=8B, B>=4, and toggle **(5B−1,1) and (6B−1,2B−1)**. The second is the reflection of (6B−1,1). Both are active by the preceding test.

For a left witness (kB−1,1), k=5 or 6, write i=bB+x, 0<=x<B. If u<B, the Lucas bridge requires x>0, u the least set bit of x, and b a submask of k−1. Indeed the low B-bit block of the bound is B−1−u; the indicated bit of i−1 vanishes exactly at this lowest-set-bit condition. Thus the small edges connect the interval [bB+1,(b+1)B] for each such b. For k=5 we keep this directly; for k=6 reflect the intervals. The six resulting connected intervals are disjoint:
```
[1,B], [4B+1,5B],
[2B−1,3B−2], [3B−1,4B−2], [6B−1,7B−2], [7B−1,8B−2].
```
No small edge cancels in the common setting.

If u=aB with a a power of two, i&u≠0 is b&a≠0. The bridge test for the left witness is that b, or b−1 at x=0, is a submask of k−1−a. For the right witness apply the k=6 test before reflection, which sends (b,x) to (7−b,B−1−x). In symmetric difference the high edges, expressed by their block numbers b at fixed x, are exactly:
```
x=0:        1—2, 2—4, 3—4
1<=x<B−1:   1—2, 3—4, 3—5
x=B−1:      3—4, 3—5, 5—6.
```
The x=0 row joins the first low interval to the third and fourth and includes the isolated point 4B. The x=B−1 row joins the second, fifth, and sixth and includes the isolated point 4B−1. Any interior x joins those two groups through blocks 3 and 4; the same row attaches every remaining interior-x site of blocks 1 and 5. Hence the graph is connected.

At widths 8 and 16 check the finite endpoint-witness menus. Neither admits a folded pair. Folded triples attaining full rank are {(2,2),(3,1),(3,3)} and {(3,1),(4,6),(11,3)} respectively.

```js
const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;};function ok(P,w,j,v){let n=P-1-w,b=pc(j)+pc(n-j)-pc(n),t=v-w;return b>0&&((b===1)!==(t>0&&(j&t)===j));}
function edges(P,w,j){let E=[];for(let u=1;u<P;u*=2)for(let i=j;i<=j+w-u;i++)if((u&i)&&i+u<P-1&&u<w&&((i-j)&(w-u))===i-j)E.push([i,i+u]);return E;}
function co(P,es){let p=Array.from({length:P},(_,i)=>i);const root=i=>i!==p[i]?(p[i]=root(p[i])):i;for(const [a,b]of es)p[root(a)]=root(b);const M={};for(let i=1;i<P-1;i++)(M[root(i)]??=[]).push(i);return Object.values(M);}

function folded(P,G){const E=new Map;for(const [w,j]of G){if(!ok(P,w,j,P-2))throw Error("inactive");
  for(const a of edges(P,w,j)){const s=a.join();if(E.has(s))E.delete(s);else E.set(s,a);}}
  return co(P,[...E.values()]).length;
}
for(const P of [8,16]){
 for(let a=3;a<P-3;a+=4)for(let b=3;b<P-3;b+=4)
  if(folded(P,[[a,1],[b,P-2-b]])===1)throw Error("two suffice");
 const G=P===8?[[2,2],[3,1],[3,3]]:[[3,1],[4,6],[11,3]];
 if(folded(P,G)!==1)throw Error("three fail");
}
for(const P of [32,64,128,256,512,1024]){const B=P/8;
 if(folded(P,[[5*B-1,1],[6*B-1,2*B-1]])!==1)throw Error("disconnected");
}
```

This prices reusable gates and simultaneous settings in a frozen coefficient experiment. It makes no claim about a physical prime-tape perturbation or about correction of faults in reused raw reads.
