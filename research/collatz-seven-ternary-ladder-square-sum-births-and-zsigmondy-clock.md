# One 7–21–63 ladder, three different exact thresholds

Put Q_j=7·3^j, a_j=(Q_j−1)/2 and b_j=(Q_j+1)/2. Thus the first rungs are (3,4),(10,11),(31,32). The affine updates a_(j+1)=3a_j+1, b_(j+1)=3b_j−1 preserve adjacency and triple the marked sum. These are the two signed *affine* Collatz branches, not common shortcut iterates. The older [signed dyadic clock](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md) tracks actual shortcut parity separately.

## Exact birth of a shortest square-sum path on every rung

Use the square-sum graph on positive integers at most H. None of the pairs is an edge since v₇(Q_j)=1. None has a common neighbor: its two edge-square labels would differ by one, impossible for positive squares. The least H admitting a path of length three is
`13, 38, 32, 229, 284, 913, b_6, b_7, b_8, …`;
in fact it is b_j for every even j≥2 and every odd j≥7.

A path a→u→v→b amounts to r²+t²−s²=Q, with u=r²−a, v=t²−b and s²=u+v. For equal outer labels r=t, this becomes 2r²−s²=Q. Since 2 is a nonsquare mod 3, its 3-valuation is even (if it is divisible by 3 then both r and s are, so divide by 9). Thus **no odd rung has an equal-outer-label bridge**. For j=2h≥2 take r=t=2·3^h, s=3^h. The interior pair is ((3^j+1)/2,(3^j−1)/2), making the entire bridge lie below b_j; in particular 31→5→4→32 uses squares 36,9,36. This is an exact factor-seven lowering of the marked pair sum, not Collatz descent. At j=0 that construction hits zero, and the first actual bridge is 3→13→12→4.

For an arbitrary three-edge bridge use alternating affine shifts along it: apply x↦9x+4,9x−4,9x+4,9x−4 successively on its vertices. Each edge sum multiplies by 9, hence remains a square. The endpoints become a_(j+2), b_(j+2), and if the old path fit below b_j the new one fits below b_(j+2). Between shores, images cannot coincide since they differ modulo 9; within each shore the maps are injective. This is literally the two-rung signed affine update at the endpoints, with a different sign on the internal vertices.

The first odd rung at which a three-edge bridge fits already at b_j is j=7. The witness is 7654→810→4666→7655, with roots (92,74,111); the alternating lift handles every later odd rung. Its roots even have a second arithmetic source: 74=2·37, 111=3·37, and (92+37√−5)=−(1+2√−5)(2+√−5)^3. Taking norms gives 92²+5·37²=21·9³=Q₇. At the earlier odd rungs the shortest paths first fit at 38 (10→26→38→11), 229 (94→27→229→95), and 913 (850→111→913→851). These minimum *orders* are certified by the small square-root enumeration below. They are not Hamiltonicity claims.

## The primitive separation clock uses 49, not 7, at gap six

The exact rung difference is Q_(j+d)−Q_j=7·3^j(3^d−1). For a prime p∤21, equal centered readings mod p are equivalent to ord_p(3) dividing d. By [Zsigmondy](https://zenodo.org/records/2131326) the multiplier 3^d−1 admits a primitive prime for d≥3. For d=6 the only primitive prime is 7, since 3⁶−1=2³·7·13 and 13 is old from gap 3. But mod 7 *every* Q_j is zero: this prime's clock is hidden one digit down by the persistent factor 7. Mod **49**, equality returns exactly at gaps divisible by six because ord₇(3)=6. For all other d≥3 a primitive prime cannot be 7, so no extra digit is needed for this reason. Gap 2 is the Zsigmondy exception (3+1=4); modulus 8 is a clean clock of order 2 on the centered coordinates. This is a gap clock, not a new prime appearing in the rung value itself.

## Tournament count: 63 first at order 8, then the ray is multiplicative

For the [Chan–Pak setting](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/THM-4986-the-7-21-omission-proof-has-an-exact-spanning-tree-twin-block-floor-crevasse-lemma-and-the-first-creator-contrast.md), 7 and 21 are the known omissions. Here is an explicit order-eight witness for 63. Start with the increasing tournament on 0,…,7 and reverse just the arcs 0→3, 0→4, 0→7. Any Hamiltonian path consists of an increasing subsequence, 0, and the increasing complement. The predecessor of 0, if present, must be 3,4,7; the successor, if present, must be outside that set. Number of allowable subsets with last element respectively absent,3,4,7 is 1,3,7,52, giving 63. An exhaustive Hamilton-spine replay below rules out order 7, hence smaller orders too (add singleton ordinal summands without changing the count). An ordinal sum with a directed triangle multiplies path count by three. Thus every 7·3^j for j≥2 is attained on this ray, with an explicit tournament of order 8+3(j−2). This does not settle whether other odd rays are complete. Square paths occur on the two omitted rungs already, whereas equal-outer-label square bridges fail on *every* odd rung; a tournament count, square-sum path, and primitive period are distinct readings.

## Portable replay

```js
const check=(x)=>{if(!x)throw Error("replay");};
const targets=[[0,13],[1,38],[2,32],[3,229],[4,284],[5,913],[7,7655]];
for(const [j,H] of targets){
  const a=(7*3**j-1)/2,b=a+1;
  let best=Infinity;
  for(let r=Math.ceil(Math.sqrt(a+1));r*r-a<=H;r++)
    for(let t=Math.ceil(Math.sqrt(b+1));t*t-b<=H;t++){
      const u=r*r-a,v=t*t-b;
      if(new Set([a,b,u,v]).size===4 && Number.isInteger(Math.sqrt(u+v)))
        best=Math.min(best,Math.max(b,u,v));
    }
  check(best===H);
}
function paths(w){
  const n=w.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
  for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  for(let m=1;m<=F;m++)for(let i=0;i<n;i++)if(D[m*n+i])
    for(let e=w[i]&~m;e;e&=e-1){const bit=e&-e;D[(m|bit)*n+31-Math.clz32(bit)]+=D[m*n+i];}
  return D.subarray(F*n).reduce((a,b)=>a+b,0);
}
const n=7, slots=[];
for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)slots.push([i,j]);
for(let k=0;k<1<<slots.length;k++){
  const w=Array(n).fill(0);
  for(let i=0;i<n-1;i++)w[i]|=1<<(i+1);
  slots.forEach(([i,j],t)=>{if(k>>t&1)w[j]|=1<<i;else w[i]|=1<<j;});
  check(paths(w)!==63);
}
check(paths([102,252,248,241,225,192,128,1])===63);
```
Every tournament may be labeled along a Hamiltonian path (the standard insertion argument); this is why the 2^15 order-seven Hamilton-spine masks suffice.
