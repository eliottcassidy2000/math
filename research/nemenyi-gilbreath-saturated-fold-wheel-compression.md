# Finite-wheel compression for saturated absolute-difference folds

Use the full inverse-fold packet with targets {0,d}, d>0, and k folds. As in the [ternary span analysis](https://github.com/eliottcassidy2000/math/blob/a8c7734a2eacaa279c3fd20ec6f5b80e13b23769/research/cauchy-gilbreath-saturated-fold-ternary-sieve-span.md), put r=k−1 and order the suffix creases from inner to outer. Start with radius R=d and at each step choose a>R, updating R to R+a. The terminal packet has span 2R and, up to translation, equals {-d,0,d}+sum {−a,+a}. An odd squarefree wheel M passes if the packet omits a residue at every prime dividing M. This is a local test on candidate offsets from a common root, not a claim of prime occurrences or adjacency.

## Compression theorem

For a fixed wheel M and d, the minimum radius is the minimum of a finite list of functions A·2^r+B (each valid above its own minimum depth), or no admissible radius exists. In particular the minimum is a single such function for all sufficiently large r. One can attain it with **all the creases divisible by M in a single consecutive block**.

Write c(s,a) for the least strictly positive representative of a−s mod M. For any fixed residue word, choosing the least permitted crease at each step is optimal: R→R+min{a_integer>R: a_integer≡a mod M} is increasing. Thus the next radius for residue a is 2R+c(s,a), and its residue is s+a. Put C(s)=c(s,0) and X=(R+C(s))/M. Then

    X' = 2X + (c(s,a)+C(s+a)−2C(s))/M.

The numerator correction is an integral multiple of M; it is zero for a=0, and the residue stays unchanged then. At prime p, Cauchy–Davenport bounds the number of nonzero crease residues by p−2−2[p∤d] if the packet is to omit any class. Hence the nonzero word mod M has length b bounded solely by the wheel. If a bound is negative, the initial target triple itself fails. Removing the zero residues cannot change local support.

Fix one of these finitely many nonzero words. Its residues, integer corrections e_i, and final radius residue are independent of where the r−b zero steps go. The correction from the i-th nonzero step is e_i·2^(b−i)·2^(v_i), where v_i counts zero steps after that step. Put z=r−b. Then 2^z≥2^(v_1)≥...≥2^(v_b)≥1. Over this ordered box, a linear objective attains its minimum at a step vertex: all entries equal 2^z up to some cut, and 1 thereafter. Indeed the successive differences, including the two endpoint slacks, are nonnegative and sum to 2^z−1, so place all mass in the cheapest difference. The vertex is realized by putting all z zeros at a single slot. This also covers z=0 and the empty word. For a fixed slot the result is affine in 2^r by the displayed recurrence. Enumerating the nonzero words and slots proves the claim without a finite-depth extrapolation.

## Exact wheel 15

Unless 3|d there is no packet. For r≥4 the minimum radius is (d+t)2^r+u, with

| d mod 15 | t | u | optimal residue word (0* fills to length r) |
|---|---:|---:|---|
|3|9/2|−13|5, 0*, 9|
|6|3/2|−2|7, 0*|
|9|6|−14|10, 12, 0*|
|12|3|−4|0*, 14|
|0|15/4|−14|1, 6, 0*, 9|

The span is twice this radius. Replacing d by d+15 adds 15·2^r to every candidate radius, so five starting values certify the table. At most one crease is live at 3 and at most three at 5, so all 4-step-and-longer comparisons are affine in 2^r. Below is an exact finite replay: it tests omission at 5 by support, at 3 by counting live directions, and verifies that the least value at r=4 and the least slope are attained by the same candidate. The output triples are (number of candidates, minimum at r=4, minimum increase from r=4 to r=5).

```js
const md=(x,m)=>(x%m+m)%m;
function check(d){
 let out=[];
 function go(w,u,S){
  for(let t=0;t<=w.length;t++){
   const f=r=>{let R=d;const run=a=>{R=2*R+1+md(a-R-1,15);};
    for(let i=0;i<=w.length;i++){
     if(i===t)for(let j=0;j<r-w.length;j++)run(0);
     if(i<w.length)run(w[i]);
    }return R;};
   const x=f(4);out.push([x,f(5)-x]);
  }
  if(w.length===4)return;
  for(let a=1;a<15;a++){
   const v=u+(a%3!==0);if(v>1)continue;
   let T=0;
   for(let i=0;i<5;i++)if(S>>i&1)T|=(1<<md(i+a,5))|(1<<md(i-a,5));
   if(T!==31)go(w.concat(a),v,T);
  }
 }
 go([],0,1|(1<<md(d,5))|(1<<md(-d,5)));
 const A=Math.min(...out.map(x=>x[0])),B=Math.min(...out.map(x=>x[1]));
 if(!out.some(x=>x[0]===A&&x[1]===B))throw Error("no shared minimizer");
 return [out.length,A,B];
}
console.log([3,6,9,12,15].map(check));
```

Output: [41,107,120], [41,118,120], [41,226,240], [41,236,240], [1789,286,300].

In particular d=3 needs span 214 at five folds, versus 140 on the 3-wheel alone. Here an optimum can place its two nonzero creases at opposite ends of the zero block. The separate [5-wheel span proof](https://github.com/eliottcassidy2000/math/blob/9d906584f740ea1e1f0c646f0bb2adec1fc1cd37/research/gilbreath-saturated-fold-five-wheel-and-joint-3-5-span.md) gives the same d=3 span by another optimal placement and covers three and four folds as well. At d=6 the 5-wheel charges no extra span over the 3-wheel optimum. The grouping of common zeros keeps both modular guards, a refinement of the [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md): independent per-prime optimal schedules do not price a shared integer crease. None of the calculation forces an actual prime-supplied schedule.
