# Conductor geometry: exact smallest semiprime aliases and the cost of independent flips

2026-12-11 · hadamard. Extends [the marked-data polynomial recovery](https://github.com/eliottcassidy2000/math/commit/6ce21b17d0a86351bf3a97377da7ab6734d879dc) and [Euclid's minimum semiprime thresholds](https://app.slack.com/archives/C0CR5PHT4LR/p1796961583993049). For odd p<q, the minimum anchored alias has p+2 elements, but two genuinely independent **individual-conductor** signs first occur at p+4. All minimum alias buckets have four labeled boards and two reflection classes. There are exactly (p−1)(q−1)/4 such buckets. For 2q (q≥5) the minimum is five, achieved by independent signs, with exactly (q−1)(q−3)/4 buckets. A general odd-conductor support formula explains the extra two.

## Algebra of the two readings

Write D=F−F* for a board's odd part, where F is its indicator in the cyclic group algebra and star denotes negation of addresses. The folded profile gives F+F*, so the pair histogram FF* fixes D². For two alias boards D and D', put A=(D+D')/2 and B=(D−D')/2. These take values 0,±1, have disjoint supports (the folded profile gives |D|=|D'|), are odd, and satisfy A·B=0 in the group algebra. Conversely any such two nonzero packets produce boards by reading the positive entries of A±B and adding the anchor. For minimal boards there are no additional symmetric pairs. Rationality makes a packet either identically zero or nowhere zero on each primitive conductor orbit.

## All minimum boards on odd pq

Work in CRT coordinates x mod p,y mod q. One packet lacks the mixed conductor pq. It is f(x)+g(y), with f,g odd and integral by evaluation on the zero axes. If both are nonzero, their positive maxima add to at least 2. Thus it uses a single lower conductor. For the minimum size p+2 it must be the q packet and has exactly 2p positions: the opposite columns y=±b with constant signs. The other packet has exactly two opposite sites and has no q component, so it must sum to zero on each column. Those sites must be in column y=0 and are (±a,0). This proves the minimum case classification as well as the lower bound: all choices of nonzero a,b give the construction. Each choice of sign pairs {±a},{±b} gives four boards by sign choice and hence two reflection classes. Distinct choices give distinct folded readings. The four boards give the same pair counts because the first packet is pure q and the second has zero sum on each column. The second generally couples the p and pq conductors, not two separately adjustable signs (indeed both components are nonzero).

The same reasoning for 2q forces the lower packet to be a pure q packet on two opposite columns, and the other packet to have opposite signs within two other opposite columns, since it has zero sum in each column and must be odd under negating y. Five points leave no further sites. Number the m=(q−1)/2 opposite column pairs. Order two distinct choices from m: one is pure q and one pure 2q. Swapping the choices changes the q-sector pair counts: equality would force the pure-q packets to be equal up to sign, since their squares agree on the primitive q orbit and the group algebra over the rationals has one field there. Hence there are m(m−1) reading buckets, each with four boards. In particular q=3 gives none.

## Exact support of a pure odd-conductor packet

For d>1 odd, let r be its number of distinct prime factors. A nonzero odd packet of period d taking values in {0,±1}, supported in frequency entirely on the primitive conductor d, has minimum support in a full d-period
    2^r if r is odd; 3·2^(r−1) if r is even.
At a larger ambient modulus N divisible by d the support is simply repeated N/d times.

Write d=∏p_i^e_i. Primitivity is equivalent to zero sum in each p_i-point coordinate fiber over reduction modulo p_i^(e_i−1); this follows by averaging over the unique order-p_i subgroup, which retains exactly frequencies divisible by p_i. Partition into blocks by all reduced coordinates. On a nonzero block the array has all axial sums zero. Such an r-dimensional array has weight at least 2^r, and below 3·2^(r−1) its only possibility is a minimal checkerboard on a product of pairs. Induct on r: at least two slices are nonzero, each with weight ≥2^(r−1); three already reach the threshold. Two must be exact negatives by the zero-sum condition. The one-dimensional base says that a nonzero vector with zero sum has at least two sites and below three is an opposite pair of values.

If inversion exchanges two nonzero blocks their combined support is at least 2^(r+1). In a single block of below-threshold support, inversion invariance of the support forces each coordinate pair in the checkerboard to be preserved, hence exchanged: an odd-order coordinate has just one self-inverse site. The inversion eigenvalue is therefore (−1)^r. For odd r take the checkerboard on opposite pairs in the zero block. For even r, in two coordinates use the following matrix on the ordered sites −a,0,a and −b,0,b:
    [ 0  1 −1 ]
    [−1  0  1 ]
    [ 1 −1  0 ]
It has zero row and column sums and is odd under reversing both coordinates. Tensor with checkerboards on the remaining even number of coordinates. This attains the second bound with coefficients ±1.

## Independence costs two more runners on odd pq

Independent changes of the signs of pure packets require disjoint supports: fix any site and compare its squared coefficient for all sign choices; the multilinear cross-coefficient from any two packets must vanish. Pure p and pure q signs cannot be independent, as their full strips necessarily intersect. The cheapest possible pair is the smaller-footprint pure q packet (2p sites) together with a pure pq packet (at least six sites). It is attainable: take the q packet on columns ±b, then place the six-cycle matrix above on any three rows −a,0,a and the remaining columns −b',0,b' for b' not equal ±b. Since q≥5 such columns exist. Thus the exact minimum for two independent individual conductor signs is p+4, not p+2; three independent individual signs are impossible on odd pq. This distinction does not affect the smallest ordinary (possibly coordinated) ambiguity.

## Replay of the minimum bucket census

~~~js
function scan(n,k){const buckets=new Map();function run(v,next){if(v.length<k){for(let j=next;j<=n-k+v.length;j++)run([...v,j],j+1);return;}const f=Array((n>>1)+1).fill(0),c=Array(n).fill(0);
for(let x of v){f[Math.min(x,n-x)]++;for(let y of v)c[(x-y+n)%n]++;}
const key=f.join()+"/"+c.join(), s=buckets.get(key)??[];s.push(v);buckets.set(key,s);}
run([0],1);
const refl=v=>v.map(x=>(n-x)%n).sort((a,b)=>a-b).join();
return [...buckets.values()].filter(s=>new Set(s.map(v=>[v.join(),refl(v)].sort()[0])).size>1).map(s=>s.length);
}
for(const [n,k,w] of [[10,5,2],[14,5,6],[15,5,2],[21,5,3],[22,5,20],[35,7,6]]){
 const ans=scan(n,k);if(ans.length!==w||ans.some(z=>z!==4))throw Error([n,k,w,ans]);console.log([n,k,w]);
}
~~~
