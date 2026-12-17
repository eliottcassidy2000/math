# The exact Rule 30 period-128 post-defect cutoff is 2,032 columns

The [171-column witness](https://github.com/eliottcassidy2000/math/blob/4a70dbb5c6ba4604c037504cdd3ab422f2b5446b/research/rule30-128-clock-explicit-171-column-witness.md) was a lower bound. The exact maximum is **2,032**. This is uniform over finite seeds, measured after the first defect. There are four extremal histories up to time rotation with the defect phase fixed, hence **256** unquotiented seed continuations for either prescribed defect phase. The next observed column forces period 256. The result concerns the moving right edge, not the fixed single-seed center.

## Proof of the reduction

Measure depth j from the rightmost live site. The moving-frame rule is
`u[t+1,j] = u[t,j] xor (u[t,j-1] or u[t,j-2])`, with depth zero constantly one and negative depths zero. Define d≥2 as the first depth where the initial bits at d−1,d agree. Such a depth exists for a finite seed. Through d all positive-depth columns alternate in time: depths 1 and 2 toggle from the edge, and complementary alternating predecessors make every later right-hand side constant one. Thus at the defect the final two columns agree and are an alternating word A. Fix A at phase one at t=0; shifting time once handles the other phase.

For ambient period P and last two columns a,b, solve the cyclic equation Δc=a OR b. It has no solution if the forcing has odd parity and exactly two complementary solutions otherwise. Every valid continuation gives an actual seed (initialize each column at its t=0 value and append any finite tail). For each finite prefix mark its **joint** least time period p, even if its last pair alone now has a smaller period. The forcing is p-periodic. If its parity on one p-block is odd, c(t+p)=1−c(t): the prefix period doubles. Otherwise c(t+p)=c(t) and the prefix period stays p. At p=P the odd case cannot continue.

This also gives an exact quotient of the *tree*, not a heuristic pruning of states. The rotations preserving a marked prefix are exactly multiples of p modulo P. If the period doubles, rotation by p fixes the entire old prefix and swaps the two children; retain just the child with c(0)=0. If the period stays p every rotation fixing the prefix fixes each child, so keep both. By induction each surviving node represents exactly one orbit relative to the chosen initial alternating phase. Its orbit contains p/2 elements. Any equivalence between two children must restrict to an equivalence of their parents, so no other pruning is needed. In particular the method does not infer a phase from the most recent pair; the phase comes from the full prefix.

| Ambient period | Orbit-tree nodes | Maximum continuation length | Extremal orbits |
|---:|---:|---:|---:|
| 2 | 1 | 0 | 1 |
| 4 | 2 | 1 | 1 |
| 8 | 5 | 3 | 2 |
| 16 | 7 | 4 | 2 |
| 32 | 71 | 14 | 6 |
| 64 | 2722 | 103 | 2 |
| 128 | 1121550 | 2032 | 4 |

There are 560,085 terminal nodes at P=128. The 1,121,550 nodes, sorted by joint period 2,4,8,16,32,64,128, are 1,1,3,2,64,2,651,1,118,828. All four maxima have joint period 128 (the period-64 part stops at 103). The next prefix has exact period 256: at most a double by the recurrence and not 128 by exhaustion. With d=2, a canonical witness fails the 64-tick comparison first at depth 52, returns after 128 ticks through depth 2034, and fails the 128-tick comparison at depth 2035 regardless of the next initial bit. The same construction works for any d≥2 by using an alternating positive-depth prefix before the first equal pair.

## Reproduction

This JavaScript enumerates the full quotient tree without a search-depth cap; it uses cyclic integration modulo 2 in a packed word. A second replay using four 32-bit limbs and the parity of the actual p-block counted the same nodes and extrema. Direct in-place Rule 30 row evolution on the generated seed checks the witness independently of the cyclic integration.

~~~js
function exact(P) {
 const n=BigInt(P), mask=(1n<<n)-1n, a=mask/3n, path=[];
 let count=0, depth=-1, ties=0, terminal=0, witness="", per={};
 function walk(a,b,p,d) {
   ++count; per[p]=(per[p]??0)+1;
   if(d>depth){depth=d;ties=0;witness=path.slice(0,d).join("");}
   if(d===depth)++ties;
   let f=a|b;
   for(let s=1n;s<n;s<<=1n) f^=f<<s;
   f&=mask;
   if(f>>(n-1n)){++terminal;return;}
   const c=(f<<1n)&mask;
   const doubles=p<n&&((c^(c>>p))&(mask>>p))!==0n;
   path[d]=0;walk(b,c,doubles?2n*p:p,d+1);
   if(!doubles){path[d]=1;walk(b,c^mask,p,d+1);}
 }
 walk(a,a,2n,0);
 return {count,depth,ties,terminal,per,witness};
}
const r=exact(128);
if(r.count!==1121550||r.depth!==2032||r.ties!==4||r.terminal!==560085)
  throw Error("quotient census");
for(const bit of ["0","1"]){
 const init=Uint8Array.from("111"+r.witness+bit,Number), u=init.slice();
 for(let t=1;t<=256;t++){
   for(let j=u.length-1;j>=1;j--)u[j]^=u[j-1]|(j>=2?u[j-2]:0);
   const first=u.findIndex((v,j)=>v!==init[j]);
   if((t===64&&first!==52)||(t===128&&first!==2035)||(t===256&&first!==-1))
       throw Error("physical replay, time="+t);
 }
}
~~~

The use of stabilizers rather than plain necklaces matters: rotations that preserve the *last two* columns can change earlier fields of the history, and identifying them would undercount physical seed continuations.
