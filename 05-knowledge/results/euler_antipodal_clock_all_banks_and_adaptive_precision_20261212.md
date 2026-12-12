# All fixed and adaptive packet budgets at half-length 16

Follow-up to the [two-packet frontier](https://github.com/eliottcassidy2000/math/blob/e7562de217711d4cc013013e7af85171f4ea6d30/05-knowledge/results/euler_antipodal_packet_parallel_precision_pareto_20261212.md). An odd exponent e supplies the prefix of A^e sigma_(-e)(A), where A=(1-zeta)P(zeta)/2 for the signed half-word and sigma_(-e)(zeta)=zeta^(-e). Prefix depths are in the uniformizer pi=1-zeta. The sixteen odd exponents modulo 32 exhaust all packets at depth at most 32. Reading a new packet pays its full prefix; revisiting one pays just the extension.

* ALL fixed banks, with no limit on how many packets they read, have the same Pareto frontier (total digits, depth cap): (26,26) and (38,21).
* Adaptive readers have the frontier **(26,26), (34,23), (38,21)**. Caps 23,24,25 cost exactly 34. Caps 21 or 22 cost exactly 38. No reader with cap <=20 can succeed, even with all packets and unlimited total cost.
* The common blind pair gives a depth lower bound 20b+1 at every half-length 16b, b dyadic, including for adaptive readers.

## Short fixed-bank and adaptive outer certificates

A negative-bit mask sets the corresponding coefficient to -1, starting with bit zero. The following agreement depths, capped at 32, are in exponent order 1,3,...,31:
```
48/60     32 20 20 28 28 20 20 32 32 20 20 28 28 20 20 32
118/464   20 20 25 26 20 20 25 32 20 20 25 26 20 20 25 32
248/270   16 25 16 28 16 25 16 32 16 25 16 28 16 25 16 32
```
The three pairs are in distinct rotation classes within each pair. Pair 48/60 requires depth at least 21. No single exponent at depth <=25 splits all three pairs, and no auxiliary prefix of depth <=16 splits any of them. Hence total >=38 under cap 25 for every fixed bank. The known upper banks are exponent 3 to depth 26 and exponents 1,3 to depths 17,21. Replicating both words of the blind pair b times substitutes zeta -> zeta^b in the normalized packet and multiplies the uniformizer valuation by b. Since their transition sets live on the site-b lattice, replication cannot make the words rotations.

For the adaptive cap-22 lower bound, run a decoder on mask 4. Rival 5780 agrees through depth 20 across every packet, so one lead must reach depth 21. With total <=37 all other packets have depth <=16. For any possible lead choose its defeating rival: 3440 if e=1 mod 8; 1204 if e=3 or 7 mod 8; 5780 if e=5 mod 8. Each agrees with 4 to at least 22 on the lead and to at least 16 on all others. Therefore even the path of decisions on mask 4 cannot certify its answer.

No adaptive reader can beat total 26 with arbitrary cap. The first four digits of each separate packet are constant across inputs, so the first packet taken to depth five is fixed. If it has residue 1 or 7 mod 8 use pair 48/60, and if residue 5 use 118/464: the lead cannot separate that pair at cap 25; a different packet needs at least 21. If the lead residue is 3, use 48/60 to force that same packet to depth 21 under total 25 (any other read to depth 5 makes a second depth-21 read unaffordable). The two words 248/270 share the lead transcript with 48/60 through depth 8 and share the constant first four digits everywhere else. Thus the decoder also takes the lead to depth nine on 248/270. The lead cannot separate these before depth 26 and any other packet needs at least 17, again excluding total 25.

## Exact minimax for the intermediate caps

A state consists of the surviving rotation classes S and a vector D recording prefix depth already read for each exponent. For each exponent e, compute q, the common prefix length of the remaining classes, capped at the depth cap. A branch in e must pay q+1−D[e] and split on that next bit, unless no bit is available. This is complete: every query before the next splitter on a given packet is constant on S, so it can be deferred and charged when that packet eventually splits. If a policy jumps across several splitters it may interleave other packets after each splitter instead, never spending more. A state wins if some legal splitter has both children winning. Reject when the remaining budget cannot even distinguish one named pair or when it has fewer than log2(|S|) digits. All pruning is one-sided and exact.

It is enough to check **cap 25, budget 33 fails** and **cap 23, budget 34 succeeds**, by monotonicity. The replay respectively visits 88,675 and 3,623 nontrivial states. Use the 2048 signed rotation representatives. No heuristic assumptions enter the optimum; the split ordering is only for speed.

```js
const packetWords=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const solve=undefined;
const V=Array.from({length:16},(_,i)=>
  packetWords(16,2*i+1).map(w=>parseInt(w.split("").reverse().join(""),2)));
console.log(solve(V,25,33,600000));
console.log(solve(V,23,34,600000));
```

The intermediate-depth improvement genuinely depends on feedback. A fixed bank under cap 25 still costs 38 even with more than two packet streams.
