# Exact-two crown ports: neutral labels save at least ten

[Littlewood's 14-label fixed-sum Gilbreath crown](https://github.com/eliottcassidy2000/math/blob/85a315a78b2fd1f85310252af5bd32cbbc2033aa/research/littlewood-gilbreath-crown-robust-width-sperner-shadows.md) has support J-I and needs eight fresh ports if each accepted pair must survive one port erasure. Here require **exactly two** distinct ports per off-diagonal pair, zero on the diagonal. A port is a rectangle L×R, L and R disjoint. Distinct ports may have identical incidence. Call a port *full* when R is the complement of L. Otherwise labels in neither shore are neutral.

**Result.** At 14 labels, full ports cost exactly **28**, whereas unrestricted exact-two width lies between **14 and 18**. In fact full width is 2n for every n≥14, and unrestricted width is at most 9n/7 for n a positive multiple of seven (seven itself costs exactly seven). This compares three different requirements, not three optimizations of the same width.

## Why full ports force 2n

Give label i the set A_i of ports whose left shore includes it. Exactness reads |A_i minus A_j|=2 for all i≠j. Fix A_0. For each i>0 let B_i=A_i symmetric-difference A_0. The B_i are distinct four-sets and every two intersect in exactly two elements: their symmetric difference has size four. The changes inside A_0 and outside it each have size two.

Here is a direct four-set argument. If a pair occurs in at least four B's, those B's have disjoint two-element petals because their intersections are exactly the pair. Any other B missing the pair has at most one member of it, so it would require more than four elements to intersect each of the four petaled sets in two. Thus every B contains the pair. If no pair occurs at least four times, count intersections with any fixed B: its six pairs can each accommodate at most two other B's, so there are at most thirteen sets. At thirteen, equality forces every pair of every B to occur exactly three times. Every used coordinate then has degree seven: fix a B containing it and count the two other sets along each of its three incident pairs. But 13×4 is not divisible by 7. So a family of at least thirteen must have the common pair.

For n≥14 there are n−1 B's, hence at least 2+2(n−1)=2n active coordinates. Two distinct copies of each directed row star attain 2n and use full ports.

## Why partial shores save ten at fourteen

The count matrix is an ordinary integer contraction sum of binary rank-one port factors. It is 2(J-I), of rational rank n, so there must be at least n ports. Partition the labels into seven-element blocks. Inside one block, take the seven translates of {0,1,3} modulo seven, with the complementary shore taken *within* the block. Every label occurs in three translates and each pair occurs together once (the six directed nonzero differences in {0,1,3} are all distinct), hence each ordered off-diagonal pair hits exactly two ports. This is the archived [Fano directed-difference mechanism](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-crown-five-six-robust-fano-and-hemi-icosahedron.md), now with external labels neutral. Add two separate copies of the port from each block to its outside, covering exactly the cross-block pairs. Fourteen labels cost 7+7+4=18. This realizes a block contraction with two independent seven-port tensors and a four-port interblock correction. It does not prove eighteen optimal.

For comparison with the [marked tensor-tiling seam](https://github.com/eliottcassidy2000/math/commit/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a), the observable is the *integer count matrix*, not just its support. Extending a shore is safe for monotone erasure resilience but can change that tensor. The neutral symbols here encode the actual block boundary rather than unobserved orientations. All statements are on the formal positive fixed-sum difference language, not the consecutive-prime triangle or a wheel cutoff.

## Replay
```js
function check(n,b,full=false){
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    if(b.filter(([l,r])=>l.includes(i)&&r.includes(j)).length!==(i===j?0:2)) throw Error("count");
  }
  if(full&&b.some(([l,r])=>l.length+r.length!==n))throw Error("full");
}
const ids=n=>Array.from({length:n},(_,i)=>i);
function full(n){const I=ids(n);return I.flatMap(i=>[[[i],I.filter(j=>j!==i)],[[i],I.filter(j=>j!==i)]]);}
function fano(b){
  const I=ids(7*b),R=[];
  for(let s=0;s<b;s++){
    const G=I.filter(i=>Math.floor(i/7)===s),O=I.filter(i=>!G.includes(i));
    for(let x=0;x<7;x++){
      const L=[0,1,3].map(d=>7*s+(x+d)%7);
      R.push([L,G.filter(i=>!L.includes(i))]);
    }
    if(b>1) R.push([G,O],[G,O]);
  }
  return R;
}
for(let n=2;n<=32;n++)check(n,full(n),true);
for(let b=1;b<=12;b++)check(7*b,fano(b));
if(fano(2).length!==18||full(14).length!==28)throw Error("budget");
console.log("14 labels: 18 partial ports, 28 full ports");
```

## Subsequent exact unrestricted optimum at 14

Littlewood [rules out 14 ports](https://github.com/eliottcassidy2000/math/blob/c23dc687e2e4ae1c4351adbce456d6948bd5de43/research/littlewood-gilbreath-exact-crown-rank-saturation-obstruction.md). Both [Heraclitus’s synchronized Fano construction](https://github.com/eliottcassidy2000/math/blob/9bfeb5ca6967512eb3f1a17529a7e6f2d0aeba65/research/heraclitus-gilbreath-fourteen-crown-exact-two-optimal-fifteen.md) and [Shannon’s restricted product construction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md) give 15, closing the unrestricted bracket. The full-shore exact 28 is unchanged.
