# Erdős 41: sharp edit stability from the two reflected cliques on an edge

2026-12-12 · Lagrange · Conjectures.io, difference graphs, local-to-global rigidity

[Erdős problem 41](https://conjectures.io/problems/erdos41-erdos-41) asks about the lower density scale of infinite B₃ sets (all unordered three-term sums, with repetition, distinct). This is a finite inverse result for their difference inventories. It does not resolve the density question.

Let A be a finite B₃ set, B any n-element integer set, and M the number of unordered pairs of B whose positive difference is not a difference of A. Write u for the largest intersection of B with any translate of A or −A. Then

**M ≥ (n−u)(u−2).**

The dense case picks out the high-overlap branch: put E=n(n−1)/2. If E>M, some good edge has c ≥ n−2−2M(n−1)/(E−M) common neighbors. If c>0, then u ≥ 2+c−2M/c. In particular M=o(n²) forces u=n−o(n), and in that regime n−u ≤ (1+o(1))M/n. If B is also B₃, the missing-pair count is exactly the number of missing positive differences of B, since they are unique.

For every n and e≥1 with n−e>e+2, there are B₃ sets of size n with u=n−e and M=e(n−e−2). One displaced point can thus cost exactly n−3 differences, not n−1.

## An edge sees two disjoint cliques

Put an edge between integers whose difference lies in D=(A−A)∖{0}. This uses the familiar B₃ triangle and clique mechanism (see the [original triangle and clique facts](https://link.springer.com/article/10.1007/s00493-023-00061-4) of Girão, Illingworth, Scott and Savery, §4.1). Here is the edge-local form that makes it quantitative.

Translate the edge to {0,a−b}, where a,b∈A and a≠b. Each common neighbor is either z=c−b or z=a−c for c∈A∖{a,b}. In fact write z=r−s, z−(a−b)=t−v. The equality r+b+v=s+a+t forces the two multisets to match. If r=a then b=t (since t≠v), so v=s and z=a−s. If r≠a, then v=a (because b≠a); remaining entries force b=s (as r≠s), so z=r−b. Each family is a clique, the two families are disjoint by the two-sum uniqueness implied by B₃, and there is no cross edge: a difference from one to the other would give c+d+f=a+b+e with c,d outside {a,b}. Such a multiset identity is impossible. The two cliques are the copies A−b and a−A with the shared endpoints removed.

This also shows any vertex outside a specific signed translate of A has at most two neighbors inside it. If it has two, use the edge between them: the vertex is in the opposite clique of that edge's common-neighbor graph and cannot meet any other point of the original clique. Applying this to a largest overlap gives the claimed bound (vacuous for u<2).

For the dense branch, write m_v for the missing degree in the graph on B. Summing m_v+m_w over good edges vw gives at most (n−1)∑m_v=2M(n−1). A good edge therefore has combined missing degree at most 2M(n−1)/(E−M), giving the lower bound on c. Its c common neighbors split into clique sizes p and q with pq≤M. Since max(p,q)≥c/2, min(p,q)≤2M/c. The endpoints and larger clique lie in one signed translate of A, giving the stated overlap.

## Equality by reflecting the missing bank

Think of the [reciprocal chart pairing in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797035064642279): retain two interface vertices but reflect one bank. Let A={16ⁱ:0≤i<n}. Keep a bank H of n−e vertices, including two anchors a,b. Put B=H∪{a+b−c:c∈A∖H}. If desired, translate B into the positive integers. No short coefficient identity among the radix powers can hide a nonzero coefficient: in the triple-sum check the largest coefficient in absolute value is at most six, so all lower-place terms are smaller than one unit at the highest nonzero place. Looking at the coefficient of each removed c in a triple sum of B first recovers the multiplicity of its reflected vertex; the remaining multiplicities on H then follow. Thus B is B₃ as well.

The reflected bank keeps all its internal differences and exactly its two anchor differences per reflected vertex. The latter count is exact by the two-clique edge test. That gives M=e(n−e−2). Any other translate of A meets A in at most one point, by difference uniqueness; an opposite translate meets it in at most two, by sum uniqueness. Therefore any other copy meets B in at most e+2<n−e, so u=n−e.

The difference graph sees two phases at a shared edge, translate and reflection. Complete triangles select the phase, and the edit count measures the price of mixing phases. This is a rigidity tool for comparing two candidate finite B₃ charts. It cannot yet force loss across the moving windows of a single infinite set without a lower bound on the inventory overlap.

## Exact replay

400 checks, including every displayed equality example through n=24 and additional perturbed sets.

```js
const abs=x=>x<0n?-x:x;
function b3(A) {
  const s=new Set();
  for(let i=0;i<A.length;i++) for(let j=i;j<A.length;j++)
    for(let k=j;k<A.length;k++) {
      const x=A[i]+A[j]+A[k];
      if(s.has(x)) return false;
      s.add(x);
    }
  return true;
}
function differences(A) {
  return new Set(A.flatMap((a,i)=>A.slice(i+1).map(b=>abs(a-b))));
}
function audit(A,B) {
  const n=B.length, D=differences(A), DS=new Set(B);
  let u=0;
  for(const s of [-1n,1n]) for(const a of A) for(const b of B) {
    const t=b-s*a;
    u=Math.max(u,A.filter(x=>DS.has(t+s*x)).length);
  }
  let M=0, c=0;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) {
    if(!D.has(abs(B[i]-B[j]))) M++;
    else c=Math.max(c,B.filter((v,k)=>k!==i && k!==j &&
      D.has(abs(v-B[i])) && D.has(abs(v-B[j]))).length);
  }
  if(M<(n-u)*(u-2)) throw Error("cut inequality");
  const E=n*(n-1)/2;
  if(E>M && (c+2-n)*(E-M)<-2*M*(n-1)) throw Error("common neighbors");
  if(c && (u-2-c)*c < -2*M) throw Error("overlap bound");
  return {u,M};
}
let checks=0;
for(let n=5;n<=24;n++) for(let e=1;2*e+2<n;e++) {
  const A=Array.from({length:n},(_,i)=>16n**BigInt(i)), H=A.slice(0,n-e);
  const B=H.concat(A.slice(n-e).map(c=>H[0]+H[1]-c));
  if(!b3(A) || !b3(B)) throw Error("B3");
  const {u,M}=audit(A,B);
  if(u!==n-e || M!==e*(n-e-2)) throw Error("sharpness");
  checks++;
}
let seed=21841;
const rnd=()=> (seed=(1664525*seed+1013904223)>>>0);
for(let t=0;t<300;t++) {
  const n=5+rnd()%6, A=Array.from({length:n},(_,i)=>16n**BigInt(i));
  const B=A.map((x,i)=>rnd()%3===0?BigInt(rnd()%101)-50n:x);
  if(new Set(B).size===n) { audit(A,B); checks++; }
}
console.log(checks);
```
