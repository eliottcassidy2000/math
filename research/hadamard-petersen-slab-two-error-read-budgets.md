# Two wrong edge reads on the named Petersen slab

This extends [Littlewood's one-error physical-edge model](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md). The six-name atlas is given: every pair of names is the question “does this pair contain the hidden name?”, with exactly three physical copies. Signing allows a single unknown global complement, independent of individual wrong answers. No physical edge can be reread.

| Recover with up to two wrong replies | Fixed | Adaptive |
|---|---:|---:|
| name | 11 | 9 |
| name and sign | 13 | 10 |

## Fixed proofs

A bank is a weighted loopless K6 with multiplicities w_ij in 0..3, n total edges, degrees d_i, and distance D_ij=d_i+d_j−2w_ij. Its answer words require distance >=5; with the sign unknown, also D_ij<=n−5. Each edge contributes to eight pair distances, hence sum D_ij=8n; the i-th row sum is 2n+2d_i. The parity of D_ij is the parity of d_i+d_j.

Unsigned n=10 cannot work. A vertex of degree zero requires all five other degrees >=5. A degree-one vertex needs degree >=6 at its neighbor and >=4 at the other four. With minimum degree two, a degree-two vertex needs >=5 at each of two distinct neighbors and >=3 elsewhere, or >=7 at its double neighbor and >=3 elsewhere. Every case exceeds total degree 20. If the minimum is at least three, at least four vertices have degree three and no edges between them. Their degree sum alone is at least 12, greater than the rest of the degree sum. An eleven-edge witness is the following tuple of weights in lexicographic pair order (01,02,...,45):
`0,0,0,1,1,0,1,1,1,1,1,1,1,1,1`.

Signed n=12 cannot work. The interval is 5..7, so the same-parity pairs have distance 6 and cross pairs have distance 7 except for L cross pairs of distance 5. Let o be the number of odd degrees. Then 96=90+o(6−o)−2L. The degree sum makes o even; only o=2 or 4 is possible, and L=1 in both. With c_i the number of opposite-parity names and l_i the number of low cross edges incident to i, the row-sum identity gives d_i=3+c_i/2−l_i. For o=2 the odd vertices have c_i=4 and need even l_i, but exactly one touches the low cross edge. For o=4 odd vertices have c_i=2, and every odd vertex would need odd l_i, impossible with a single low edge. A thirteen-read witness is
`0,0,0,1,1,1,1,1,1,1,1,1,1,1,2`.
Smaller fixed banks can be extended to size 10 or 12, respectively, so these exclusions suffice.

The same proof also removes the finite search for Littlewood's signed eight-read exclusion. Now distances are 3..5 and 64=60+o(6−o)−2L, so o is two or four and L=2; d_i=2+c_i/2−l_i. For o=2 all four even vertices would need odd l_i. For o=4 every vertex needs even l_i, but two distinct cross-pair edges cannot have all degrees even.

## Adaptive proofs and reproducible trees

Pad every leaf to the tested depth with unused physical copies. The ordinary transcript count for twelve candidates at depth nine is 12(1+9+binom(9,2))=552>512. For six candidates at depth eight the global count does not exclude a tree, but after the first answer 0 there are four candidates with two lies left and two with one. The remaining seven levels need at least 4(1+7+binom(7,2))+2(1+7)=132>128 transcripts. This branch obstruction explains why the naive information bound is off by one.

A tree below is either [pair index, zero child, one child] or a leaf bitmask. Index pairs lexicographically from zero. Labels 0..5 are ordinary, 6..11 are complemented versions. Distinguish the first, second, and third use of a pair by a fixed ordering of its three physical representatives. These trees were found by tracking the three disjoint candidate masks at exact error counts 0,1,2, with branch weight sum of remaining Hamming balls. Direct replay includes all label/error-time choices, including lies after an early stop, as below.

```js
const trees = [[0,[9,[14,[0,[9,[3,[8,[9,[3,32,16],[1,8,4]],[0,32,[4,2,32]]],[4,16,[0,[3,32,16],1]]],[10,[2,[1,[2,32,8],4],8],[1,[1,[2,16,8],4],4]]],[1,[0,[6,[3,32,16],[2,2,8]],[1,2,[1,2,1]]],[2,[0,4,[1,2,1]],1]]],[3,[4,[7,[4,[9,[3,32,16],[1,8,4]],32],[3,[0,[3,32,16],2],16]],[3,32,[3,32,[4,16,32]]]],[4,[3,[3,[4,16,32],16],16],[3,[3,32,[4,16,32]],[4,16,[0,[3,32,16],1]]]]]],[10,[2,[9,[4,[5,[2,[3,32,16],8],[0,4,2]],32],[1,[2,[1,[2,32,8],4],8],[1,[1,8,4],4]]],[6,[6,[1,[2,32,8],[0,4,1]],8],8]],[1,[9,[3,[9,[3,32,16],[1,8,4]],16],[1,[2,[1,[2,16,8],4],8],[1,[2,4,8],4]]],[1,[1,[2,[3,4,16],8],4],4]]]],[0,[0,[9,[3,[4,[5,[2,[3,32,16],8],[1,2,4]],32],[4,16,[1,[3,32,16],1]]],[10,[2,[1,[2,32,8],4],8],[1,[1,[2,16,8],4],4]]],[1,[5,[2,[3,[4,2,32],16],[1,8,1]],2],[2,[1,2,[2,4,1]],1]]],[1,[5,[2,[5,[0,[3,32,16],[1,2,1]],2],[1,[0,8,[1,2,1]],1]],[1,2,[1,2,[2,2,1]]]],[2,[1,[1,2,[2,2,1]],[2,[0,4,[1,2,1]],1]],[1,[1,[2,2,1],1],1]]]]],[0,[1,[6,[3,[8,[9,[10,[4,[2,[3,32,16],8],32],[3,[1,[3,32,16],4],16]],[1,[6,[9,[3,32,16],[1,8,4]],[2,[2,64,8],8]],[2,4,[1,8,[2,4,128]]]]],[4,[5,[4,[6,[3,32,16],[2,64,8]],32],[6,[1,[4,64,32],4],[0,64,[0,64,2]]]],[4,[4,[5,32,64],32],32]]],[4,[3,[3,[5,[2,[4,16,32],8],[1,64,4]],16],[1,16,[1,16,[2,16,128]]]],[1,[7,[3,32,[1,[3,32,16],128]],[4,16,[0,[3,32,16],256]]],[2,[1,[3,32,16],[0,128,512]],[0,128,[0,128,1]]]]]],[2,[5,[6,[7,[4,[2,[3,32,16],8],32],[3,[3,[4,64,32],16],16]],[2,[5,[6,[3,32,16],[2,64,8]],[0,64,[0,64,2]]],[7,8,[0,[2,64,8],256]]]],[9,[10,[0,[0,[4,64,32],2],2],[9,[0,[3,64,16],2],64]],[14,[7,[1,[2,64,8],4],[0,64,[0,64,2]]],64]]],[7,[4,[2,[2,[5,8,64],8],8],[4,8,[0,[1,[2,32,8],128],[1,256,1024]]]],[0,[2,[5,[2,[3,64,16],8],64],[7,8,[0,[2,64,8],256]]],[3,[0,[2,64,8],[2,2,256]],[1,256,[1,256,2048]]]]]]],[2,[1,[5,[3,[4,[5,[2,[3,32,16],8],[1,64,4]],32],[4,16,[1,[3,32,16],128]]],[1,[6,[5,[3,32,16],[6,4,64]],[0,64,[0,64,2]]],[7,4,[0,[6,4,64],512]]]],[3,[4,[1,[6,4,[6,4,64]],4],[4,4,[0,[1,32,[2,4,128]],[2,512,1024]]]],[0,[4,[3,4,[1,16,[2,4,128]]],[2,[0,[2,4,128],512],128]],[2,[0,[3,4,512],512],[5,[0,128,1],[2,512,2048]]]]]],[0,[3,[1,[2,[5,[2,32,8],[1,64,4]],[1,8,[3,8,128]]],[4,[2,4,[1,8,[2,4,128]]],[3,[0,[2,4,128],1024],128]]],[4,[4,[1,[2,16,8],[0,[2,4,128],2048]],128],[0,128,[9,[9,1,128],128]]]],[5,[0,[10,[1,8,[9,1,128]],128],[6,[9,1,[9,1,128]],[5,[1,256,1],[3,1024,2048]]]],[3,[4,[0,4,[3,1024,2048]],1024],[4,2048,[5,[0,128,1],[2,512,[3,1024,2048]]]]]]]]],[1,[2,[0,[5,[3,[4,[5,[2,[3,32,16],8],[0,64,2]],32],[4,16,[0,[3,32,16],256]]],[0,[6,[5,[3,32,16],[1,64,4]],[9,[9,2,64],64]],[10,2,[1,[9,2,64],512]]]],[3,[4,[0,[9,2,[9,2,64]],2],[4,2,[1,[0,32,[2,2,256]],[2,512,1024]]]],[1,[4,[3,2,[0,16,[2,2,256]]],[2,[1,[2,2,256],512],256]],[2,[1,[3,2,512],512],[5,[1,256,1],[2,512,2048]]]]]],[1,[3,[0,[2,[5,[2,32,8],[0,64,2]],[0,8,[3,8,256]]],[4,[2,2,[0,8,[2,2,256]]],[3,[1,[2,2,256],1024],256]]],[4,[4,[0,[2,16,8],[1,[2,2,256],2048]],256],[1,256,[6,[6,1,256],256]]]],[5,[1,[7,[0,8,[6,1,256]],256],[6,[0,[0,128,1],1],[5,[6,1,256],[3,1024,2048]]]],[3,[4,[1,2,[3,1024,2048]],1024],[4,2048,[5,[1,256,1],[2,512,[3,1024,2048]]]]]]]],[6,[2,[7,[0,[3,[1,[1,32,4],4],[0,[2,4,128],[2,512,1]]],[2,[7,[0,4,[2,512,1]],512],[5,1,[2,512,[3,1024,1]]]]],[4,[4,[0,[1,16,4],[1,2,[2,512,2048]]],512],[2,512,[2,512,[5,1,512]]]]],[5,[9,[14,1,[7,[0,[0,128,1],1],[1,256,[2,512,1]]]],[10,[9,1,[0,128,[3,1024,1]]],[0,128,[0,128,[4,2048,1]]]]],[6,[2,[7,[0,4,[2,512,1]],512],[5,[0,[0,128,1],1],[6,[2,512,1],[3,1024,2048]]]],[7,[3,1024,[3,1024,[4,2048,1]]],[4,2048,[2,512,[3,1024,2048]]]]]]],[3,[4,[1,[2,[0,[0,64,2],2],[1,[0,8,2],[3,1024,2048]]],[7,[4,[0,4,[3,1024,2048]],1024],[3,[1,2,[3,1024,2048]],2048]]],[3,[1,[1,[2,2,1024],1024],1024],[3,1024,[5,[1,256,1],[2,512,[4,2048,1024]]]]]],[8,[4,[4,2048,[4,2048,[5,1,2048]]],[5,[6,[0,[0,128,1],1],[1,256,[4,2048,1]]],[4,2048,[6,[2,512,1],[3,1024,2048]]]]],[9,[1,[2,[1,[2,2,256],512],256],[6,[2,512,[2,512,1]],[9,[1,256,512],[3,1024,2048]]]],[10,[3,1024,[1,256,[3,1024,2048]]],[4,2048,[2,512,[3,1024,2048]]]]]]]]]]];
const es=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)es.push((1<<i)|(1<<j));
for(const s of [0,1]){
  const q=9+s; let count=0;
  for(let h=0;h<(s?12:6);h++)for(let a=-1;a<q;a++)for(let b=a+1;b<=q;b++){
    let t=trees[s],d=0,copies=Array(15).fill(0);
    while(Array.isArray(t)){
      const i=t[0]; if(++copies[i]>3)throw Error("fourth copy");
      const bit=((es[i]>>(h%6))&1)^(h>=6)^(d===a||d===b);
      t=t[1+bit]; d++;
    }
    if(t!==(1<<h)||d>q)throw Error("wrong result");
    count++;
  }
  console.log(count); // 330, 792. q and -1 are sentinels, so some error schedules are repeated.
}
```

This separates a fixed comparison bank from feedback that certifies the same marked address. The result is on the slab queries, not on prime adjacency or an unrestricted gauge atlas.