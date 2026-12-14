# Exact endpoint constant for overlapping rational-anchor tapes

[Weil's sharp order of growth](https://github.com/eliottcassidy2000/abstract-structures/commit/bfe9068c2926fc279780883a34a91c67a046ad88) extends [Parmenides's two-anchor likelihood](https://github.com/eliottcassidy2000/abstract-structures/blob/fbff47c159b988479838739dcaf68e68f45c7640/abstract-concepts/erdos25-overlapping-ferrers-prime-likelihood.md). Here the endpoint comparison has an exact leading constant, for every small reference mass, including the finite correction from primes where anchors collide or cannot be read. The [CRT private-port result](https://github.com/eliottcassidy2000/math/commit/4ed017a7c06d7feb13524d86ed8b39b2925edccb) gave the useful distinction: one may enforce each prime demand separately before examining how the full constraint uses those demands.

Let s>=2 distinct rational anchors have their complete valuation tapes observed at every prime where integral. Write P for one Haar integer interrogated by all anchors, Q for independent Haar integers, and R=dP/dQ. A prime is good if all s anchors are integral and their first residues are distinct. At each exceptional prime p, put B_p=ess sup R_p in the local comparison; this is finite. Define
```
A = exp((s-1) gamma) product_(p exceptional) [B_p (1-1/p)^(s-1)].
```
Then, with natural logarithms,
```
||R||_q ~ A (log q)^(s-1)                          (q -> infinity)
sup_{Q(E)<=epsilon} P(E) ~ A epsilon (log log(1/epsilon))^(s-1).
```
The supremum is over tape events, not specifically Ferrers errors. This does not prove unrestricted #25.

## A finite calculation at each exceptional prime

Retain j integral anchors at p. If j=0 or 1, B_p=1. Otherwise let H=1+max v_p(c_i-c_j) over the observed pairs. For a realized exact valuation vector v put m=max_i v_i. All points with these valuations are in the same p^m ball fixed by any anchor at depth m. The precise depths exclude h distinct children of that ball, namely the children occupied by anchors whose prescribed depth is m. Thus at this atom
```
R_p(v) = (1-h/p) (1-1/p)^(-j) p^(sum_i v_i - m).
```
Zero-probability atoms can be discarded. If some depth is at least H, it is the only such depth and all other depths are fixed by the selected anchor. Its magnitude cancels in the formula and h=1. Hence it is sufficient to enumerate x modulo p^H, treating depth at least H as one symbol and giving it the constant ratio just computed. In particular the essential supremum is attained on a positive-Q event.

For anchors 0,1 there are no exceptional primes and A=e^gamma. For 0,2 the only exceptional prime is 2, with B_2=4 and compensator (1-1/2)=1/2, yielding A=2e^gamma. For 0,4 the common depth-one atom at 2 has ratio 4, while the split tail attains ratio 8; hence B_2=8 and A=4e^gamma. In general with 0 and integer D≠0, at each p with p^h exactly dividing D the local possible ratios are (1-1/p)^(-1)p^j for the diagonal depths j<h, and maximum p^h(1-1/p)^(-1) for the block with both depths at least h (by rescaling and then taking precisely one positive flag). Therefore A=|D| e^gamma. These examples count peaks; the L² constants depend on the shared depth differently.

## Closed form: the closest anchor maximizes a product of distances

[Laurent independently obtained the exact endpoint constant with a finite digit-trie evaluation](https://github.com/eliottcassidy2000/math/commit/ee4ada0154827a4eaa4c6c73acf53e13622b341d). The evaluation does not require enumerating atoms. For j>=1 eligible anchors at p define
```
D_p = max_(i eligible) sum_(l eligible, l != i) v_p(c_i-c_l).
B_p = (1-1/p)^(1-j) p^D_p.
```
For any positive atom choose a deepest anchor i. All shallow coordinates satisfy v_l<=v_p(c_i-c_l) by the ultrametric inequality, since v_i=m>=v_l. Also h>=1, bounding the factor 1-h/p by 1-1/p. This gives the proposed ceiling on R_p. Move sufficiently deep toward an anchor maximizing D_p. Every other depth becomes exactly v_p(c_i-c_l), and h=1, so equality holds on a positive-measure cylinder. For j=0 put D_p=0 and B_p=1. Thus the exceptional factor is p^D_p (1-1/p)^(s-max(j,1)).

In particular for distinct integer anchors a_1,...,a_s, put J_i=product_(l!=i)|a_i-a_l|. The exact constant needs only a single lcm:
```
A = exp((s-1) gamma) lcm(J_1,...,J_s).
```
A different anchor can maximize at each prime. For {0,2,5}, the three J_i are 10,6,15; the constant is 30 e^(2 gamma), not 15 e^(2 gamma). This adds an arithmetic dictionary to the digit-trie computation: the product of local peaks measures the lcm of the absolute derivatives at the roots of the monic integer-root polynomial. No such dividend is asserted for the density of the activated board itself.

## Matching moment squeeze

At good p the local peak is b_p=(1-1/p)^(-(s-1)), reached exactly when one of the s flags is positive. Prime factors are independent under Q. For p>q log q the local ratio is bounded above by 1+O_s(1/p), and E_Q(R_p-1)^2=O_s(p^-2). Taylor expansion about 1 for x>=0 up to that bound (including x=0) gives E_Q R_p^q <= 1+O_s(q²/p²) because E_Q R_p=1 and the second derivative is O_s(q²). Consequently the prime tail's contribution to log ||R||_q is O_s(q sum_{p>q log q} p^-2)=o(1), even summing over all integers. The early factors can be bounded by their peaks. [Mertens's product formula](https://doi.org/10.1515/crll.1874.78.46), with log(q log q)~log q, gives the upper leading coefficient A.

For the lower bound put y=q/(log q)^2. Enforce the peak at every good p<=y, and the finite exceptional maxima. This event F_y has a constant early-factor ratio B(y), the exceptional peaks times the product of b_p up to y. Under Q, log(1/Q(F_y))=O_s(y): the good local probability is s/p times (1-1/p)^(s-1), and Chebyshev's bound sum_{p<=y} log p=O(y) suffices. Jensen on the unrestricted independent tail gives ||R||_q >= B(y) Q(F_y)^(1/q). The probability factor tends to one and log y~log q, yielding the same A.

## Every reference mass, not just cylinder sizes

For upper bounds set L=log(1/epsilon) and use Hölder with q=L log L. Then epsilon^(-1/q) tends to one and log q~log L.

For a matching lower bound, choose y=cL with a fixed c>0 small enough that Q(F_y)>=epsilon for large L. The reference measure on the untouched tail is nonatomic: the largest point mass is bounded by the product of default flag probabilities on arbitrarily many remaining good primes, which tends to zero because sum_p 1/p diverges. Take a set D in the tail of reference mass epsilon/Q(F_y) that selects the largest values of the tail likelihood, cutting a level set if necessary. Its average likelihood is at least 1. Thus E=F_y intersect D has Q(E)=epsilon and P(E)>=epsilon B(y). Since log y~log L, this supplies the same coefficient A for all small epsilon. Selecting rare full-positive-prime cylinders alone yields sharp order only along a sequence; the independent tail fills the gaps.

At Ferrers budget K, a split-tape error at most 1/K for two anchors therefore transfers with upper bound (A+o(1)) log log K/K. For a fixed finite collection of rounded chains with independent bracket bound d/K, use epsilon=d/K in the same expression. Neither bound is a finite-X error on arithmetic counts, and no saturation claim is made for a particular Ferrers board.

## Local replay

Enumerates the capped valuation distributions for 1,280 prime-separation pairs.

```js
let checks=0;
for(const p of [2,3,5,7,11])for(let D=1;D<=256;D++){
 let d=D,h=0;while(d%p===0){h++;d/=p;}
 const H=h+1, m=p**H, atoms=new Map();
 function val(x){let v=0;while(v<H&&x%p===0){x/=p;v++;}return v;}
 for(let x=0;x<m;x++){const v=[val(x),val(x-D)], key=v.join(',');atoms.set(key, (atoms.get(key)??0)+1);}
 const prob=v=>p**(-v)*(v===H?1:1-1/p);
 const peak=Math.max(...[...atoms].map(([key,c])=>c/m/key.split(',').map(Number).map(prob).reduce((a,b)=>a*b)));
 if(Math.abs(peak/(p**h/(1-1/p))-1)>1e-11)throw Error([p,D,peak]);checks++;
}
console.log({checks});
```

The following independently checks the peak formula on 640 banks of two through six anchors.

```js
let checks=0;
function vp(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
for(const p of [2,3,5,7,11])for(let j=0;j<128;j++){
 const a=[0,1,2,3,4,5].slice(0,2+j%5).map((x,i)=>x+(j%17+1)*x*x+3*(j%5)*i);
 const D=a.map(x=>a.filter(y=>x!==y).reduce((s,y)=>s+vp(x-y,p),0));
 const H=1+Math.max(...a.flatMap(x=>a.filter(y=>x!==y).map(y=>vp(x-y,p))));
 const m=p**H, atoms=new Map();
 function val(x){let v=0;while(v<H&&x%p===0){x/=p;v++;}return v;}
 for(let x=0;x<m;x++){const v=a.map(y=>val(x-y)),key=v.join(',');atoms.set(key,(atoms.get(key)??0)+1);}
 const prob=v=>p**(-v)*(v===H?1:1-1/p);
 const peak=Math.max(...[...atoms].map(([key,c])=>c/m/key.split(',').map(Number).map(prob).reduce((z,b)=>z*b,1)));
 if(Math.abs(peak/((1-1/p)**(1-a.length)*p**Math.max(...D))-1)>1e-11)throw Error([p,a,peak,D]);checks++;
}
console.log({checks});
```
