# Rule 30: counting every returning prefix after the clock closes

This combines [the rim transfer](https://github.com/eliottcassidy2000/math/commit/b3c3a4853120c8c93209361e9a26e4d2124dd39d) with [Euler's exact horizon-128 closure](https://app.slack.com/archives/C0CR5PHT4LR/p1797026794891509). The rotational quotient is used for both: in the counting problem the two histories at a doubling must retain multiplicity two, even though they need just one state. This is the same distinction as the marked-path count versus the number of merged metagraph nodes.

## Exact renewal series

For any multiple P of four, let a_m count the length-m walks after the period-four activation, counting each initial-bit label separately and with a_0=1. A missing edge signals the first failed return, so all walks counted here consist of *closed* columns. In the phase quotient the initial phase does not change any a_m: deterministic time rotation acts by a bijection of finite suffixes. The quotient adjacency matrix M has multiplicities 0,1,2. Thus A(x)=sum a_m x^m is exactly the root row of (I−xM)^(-1) evaluated on the all-one vector.

Let f_N count returning length-N seed words whose index-zero bit is 1. Then f_1=1, f_2=2, and

    f_N = 4 + 4 ∑_(0≤m≤N−4) a_m       (N≥3).

There are two eternally alternating tails truncated to N sites, plus two words whose first repeat is the final site (there is not yet space to read the first period-four column). A first repeat at r≤N−2 has two choices at site 1 and two choices at site r+1; the remaining N−r−2 columns form the activated walk. Each possible depth corresponds to exactly one choice of r.

The initial zero string is independent padding, just as a transitive initial segment on a tournament contributes no extra path choices. If T_N counts every returning N-bit word, then T_N=1+∑_(j=1)^N f_j; 1 accounts for the all-zero word. With ordinary generating functions this gives

    F(x)=[x+x²+2x³+4x⁴A(x)]/(1−x),
    T(x)=[1+F(x)]/(1−x).

For P odd only the zero word and the word with a single 1 at the last site return, except the empty length. For v_2(P)=1 use f_1=1, f_2=2 and f_N=4 for N≥3: a repeat forces the first nonclosing column one site later, so the only allowed repeat occurs at the last site. General P reduces to its 2-part by the triangular update.

## Exact rates and a test for infinite clocks

The activated quotient is acyclic iff f_N eventually stabilizes, iff T_N is eventually affine. In the cyclic case there is a walk of every length, so f_N grows at least linearly and T_N at least quadratically. The transfer makes this a path-count criterion: a reachable strongly connected component with two internal outgoing edges (count multiplicities) gives exponential growth by concatenating two distinguishable equal-length returns through one state. Without such a component, all cyclic components are single directed cycles, and only polynomial growth is possible: a walk chooses a finite route of components, then a number of turns in each.

If L is the maximum postactivation walk length, A0=∑a_m and A1=∑m a_m, then for N≥L+3
     
    T_N = 4(1+A0)N − 4 − 4(3A0+A1).

The leading coefficient is eight times the number of leaves of the full input-labelled activation tree (finite binary trees have 2·leaves−1 total nodes). It counts histories, not states. In particular:

| P | L | A0 | A1 | T_N for N≥L+3 |
|---:|---:|---:|---:|---|
| 4 | 0 | 1 | 0 | 8N−16 |
| 8 | 2 | 7 | 10 | 32N−128 |
| 16 | 3 | 15 | 34 | 64N−320 |
| 32 | 13 | 527 | 4706 | 2112N−25152 |
| 64 | 102 | 42943 | 2129602 | 171776N−9033728 |
| 128 | 2031 | 35845439 | 23192739522 | 143381760N−93201103360 |

Thus for fair independent bits, at N≥2034 the exact probability of a return within 128 iterations in the sense of period dividing 128 is (143381760N−93201103360)/2^N. Requiring *exact* period 128 subtracts T_N at 64. A long exceptional return word is possible; its existence does not imply a positive limiting density or an infinite return.

## Exact replay

The following Node.js code keeps the minimal joint temporal period, finds a canonical time phase by retaining a bit set of possible rotations, and retains two histories at a doubling. It summarizes the complete unfolded tree by (number of nodes, sum of node depths, maximum depth). A visit to an active state is a cycle, not an ignorable collision.

```js
function go(P,cap=3e6) {
 const mask=Array.from({length:P+1},(_,i)=>(1n<<BigInt(i))-1n);
 const B=Array.from({length:P+1},(_,i)=>BigInt(i));
 const pos=new Map();for(let i=0;i<P;i++)pos.set(1n<<B[i],i);
 const mem=new Map();
 const rot=(a,i,d)=>((a>>B[i])|(a<<B[d-i]))&mask[d];
 function canon(a,b,d) {
  let c=mask[d];
  for (const x of [a,b]) {
   let z=x;
   for(let i=0;i<d&&(c&(c-1n));i++){
    const zc=c&~z;
    if(zc)c=zc;
    z=(z>>1n)|((z&1n)<<B[d-1]);
   }
  }
  let i=pos.get(c&-c);
  return [rot(a,i,d),rot(b,i,d)];
 }
 function read(a,b,d){
  while(d>1){let h=d>>1;if((((a^(a>>B[h]))|(b^(b>>B[h])))&mask[h]))break;a&=mask[h];b&=mask[h];d=h;}
  [a,b]=canon(a,b,d);
  const k=(a<<BigInt(d))|b|(1n<<BigInt(2*d));
  if(mem.has(k)){const v=mem.get(k);if(v===null)throw Error('cycle');return v;}
  if(mem.size>=cap)throw Error('cap');mem.set(k,null);
  let c=a|b;
  for(let i=1;i<d;i*=2)c^=c<<B[i];
  let odd=(c>>B[d-1])&1n; c=(c<<1n)&mask[d];
  let n=1n,s=0n,h=0;
  if(odd&&d<P){
   const v=read(b|(b<<B[d]),c|((c^mask[d])<<B[d]),2*d);n+=2n*v[0];s+=2n*(v[1]+v[0]);h=v[2]+1;
  }else if(!odd){
   const u=read(b,c,d),v=read(b,c^mask[d],d);n+=u[0]+v[0];s+=u[1]+v[1]+u[0]+v[0];h=1+Math.max(u[2],v[2]);
  }
  let out=[n,s,h];mem.set(k,out);return out;
 }
 try{return [P,read(10n,12n,4).map(String),mem.size];}catch(e){return [P,String(e),mem.size];}
}
const expected = [
 [4,1,0,0,1], [8,7,10,2,4], [16,15,34,3,6],
 [32,527,4706,13,70], [64,42943,2129602,102,2721],
 [128,35845439,23192739522,2031,1121549]
];
for (const [p,n,s,l,q] of expected) {
  const [P,stats,Q] = go(p);
  if (Q!==q || !Array.isArray(stats) || stats.join(',')!==[n,s,l].join(','))
    throw Error(JSON.stringify([P,stats,Q]));
}
```
