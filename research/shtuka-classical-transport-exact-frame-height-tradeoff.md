# Exact frame-height price for eliminating classical transport excess

The [classical marked-join observation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a30b5513180c78a73ea29f19392b3fe6c8e94b81/research/marked-join-loss-transport-entropy-classical-flag.md) gives an adapted basis with exact transport cost. The [four-chart example](https://github.com/eliottcassidy2000/abstract-structures/blob/503cf5911f4bedfed84a0ffa59663ded6c3344fd/research/marked-overlap-zero-local-delay-unbounded-height.md) shows that local indices do not bound relation height. Here the price of changing to an exact frame is itself determined, with the same two physical columns throughout.

Fix integers L≥1 and K≥3. Set a=(L,L+1), c=K a−(1,1), and A=[a,c]. This has determinant 1, so the exact global sum of classical local join costs is zero, including at every named prefix. For a change of coordinates U∈GL_2(Z), measure its size by the entry sup norm H; for a 2×2 unimodular matrix this also equals the sup norm of U^−1. Do not change the two physical columns. For each U minimize the classical transport entropy in that frame. By concavity on the supported matching polytope its minimum is the logarithm of the smallest nonzero matching product.

**Sharp formula.** Among all frames of size at most H, the minimum entropy is

    log(K(L+1−H)−1),  1≤H≤L,
    0,               H≥L+1.

For a row (u,v) of U put w=u+v and z=Lw+v. The transformed row is (z,Kz−w). When w≠0, change signs if necessary to take w≥1. Then v≥w−H (since u≤H), so |z|≥(L+1−H)|w|. When w=0, z≠0, since a row cannot be zero. At least one row has w≠0. For m=L+1−H≥1 this says both matching products are at least |z₁z₂|(K−1/m)≥Km−1, without dropping any contribution or assuming signs of the other row. The rows (1,−1),(H,1−H) have determinant one and attain Km−1. At H=L+1 choose rows (−1,1),(−L−1,L), giving the marked column matrix [[1,K],[0,1]] and a unique matching of product one. No entropy below zero is possible for nonzero integer entries, proving sharpness. For K≥3 even H=L retains a positive log(K−1) gap, then one further unit makes it vanish.

Thus an exact local loss ledger and the statement that some perfect transport frame exists cannot pay for that frame at infinity. Even the optimistic choice of transport inside every height-bounded frame retains the displayed gap. A global arithmetic comparison needs a height budget that respects which coordinate change actually carries the named relations. This is the two-column integer model of the issue, not a result about Alpöge's unknown definition or global existence.

```js
let cases=0;for(let L=1;L<=15;L++)for(let H=1;H<=L+2;H++)for(const K of [2,3,7]){
 let best=Infinity;for(let x=-H;x<=H;x++)for(let y=-H;y<=H;y++)for(let a=-H;a<=H;a++)for(let b=-H;b<=H;b++){
 if(Math.abs(x*b-y*a)!==1)continue;
 const z=L*(x+y)+y,w=L*(a+b)+b,u=K*z-x-y,v=K*w-a-b;
 const p=Math.abs(z*v),q=Math.abs(u*w);if(p)best=Math.min(best,p);if(q)best=Math.min(best,q);
 }
 const want=H>L?1:K*(L+1-H)-1;if(best!==want)throw Error([L,H,K,best,want]);cases++;
}console.log(cases);
```

The replay searches all unimodular frames at 450 small parameter triples.
