# A quadratic energy budget for signed approximate periods

Let A be a nonempty finite set of integers, N=|A|, and g the maximum number of **ordered** representations of a sum in A+A. Put \(\epsilon(d)=1-|A\cap(A-d)|/N\) and give each allowed signed generating step d that cost. If a set T of distinct shifts has a chosen walk to s of total cost w(s), then
\[
g \ \ge\ \sum_{s\in T} (1-w(s))_+^2 .
\]
Use the shortest signed walk if it is available. In a restricted footprint, minimize over whatever spellings are allowed, counting each physical position once. This is a finite certificate for the [Erdős #40 line of investigation](https://www.erdosproblems.com/40), not a theorem that a bounded-representation candidate must have these periods.

[Euler's complementary-walk box](https://app.slack.com/archives/C0CR5PHT4LR/p1797039258150609?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) uses just one sum center at a time. [Hadamard's sparse signed-walk refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797039302543499?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) sums the linear coefficient \((1-2w)_+\) at each selected shift. The quadratic coefficient above dominates it pointwise, and remains nonzero all the way to w=1 instead of w=1/2. The proof changes the observable: compare the global difference and sum energies instead of demanding a symmetric pair at a prescribed center.

**Proof.** By translation invariance and telescoping symmetric differences, \(\epsilon(s)\le w(s)\). Thus the difference multiplicity \(d_A(s)=|\{(x,y)\in A^2:x-y=s\}|\) is at least \(N(1-w(s))_+\). The identity \(\sum_s d_A(s)^2=\sum_u r_{A+A}(u)^2\) follows by exchanging the two right-hand entries in \(x-y=z-w\). The latter sum is at most \(g\sum_u r_{A+A}(u)=gN^2\). Sum the pointwise lower bounds, then divide by \(N^2\).

For finite candidates one can further replace the upper bound \(gN^2\) by \(gN^2-N\) for even g or by \((g-1)N^2+gN\) for odd g. Indeed the only odd multiplicities occur at the N diagonals u=2a. For even g, each diagonal has \(r(u)\le g-1\) and \(r(u)\ge1\); for odd g every nondiagonal has \(r(u)\le g-1\), and each diagonal can add at most \(g\) to this energy upper bound. These corrections rely on the integers, not a cyclic group with two-torsion.

## Two consequences that allow large total cost

1. If m generators of costs at most \(\epsilon\) have distinct ternary addresses, then the signed k-shell contributes
\[
2^k\binom{m}{k}(1-k\epsilon)_+^2 .
\]
All shells can be added. In particular the shell still gives an obstruction when \(1/2\le k\epsilon<1\), where the signed pointwise reflection test gives zero.

2. For any positive-step (possibly colliding) progression box S of multiplicities \(h_i\) and total cost \(L=\sum_i h_i\epsilon(d_i)\), keep the physical shifts in \(S\cup(-S)\). For \(D=\sum_i h_i d_i\), the cheapest box spelling of s and of D−s together cost at most L by using one spelling and its complement. Thus the average cost over S is at most L/2. The positive/negative copies intersect only at zero; Jensen's inequality gives
\[
g\ \ge\ 2|S|(1-L/2)_+^2-1.
\]
In particular the boxed test can remain extensive at L=1, where the original complementary-walk global bound vanishes. A further precision gain is possible by using every distinct signed box offset, not only the two copies of S.

For a check with four shifts 1,16,256,4096 and a 5-by-5-by-5-by-5 integer box, each generator costs 1/5. The one-sided complementary-corner budget is 3.2; all signed offsets give 20.52 using just the four losses. Neither number estimates this box's actual maximum (625); the point is a strictly stronger certificate from the same inputs.

```js
function check(A,ds,hs){
 const n=A.length, set=new Set(A), sum=new Map, dif=new Map;
 const put=(m,x)=>m.set(x,(m.get(x)||0)+1);
 for(const a of A)for(const b of A){put(sum,a+b);put(dif,a-b);}
 const g=Math.max(...sum.values()),sq=m=>[...m.values()].reduce((s,n)=>s+n*n,0),E=sq(sum);
 if(E!==sq(dif))throw Error("energy");
 const eps=ds.map(d=>n-A.filter(a=>set.has(a+d)).length);
 const L=eps.reduce((t,e,i)=>t+e*hs[i],0);
 let signed=new Map([[0,0]]),S=new Set([0]);
 for(let i=0;i<ds.length;i++){
  const next=new Map,b=new Set;
  for(const [s,v] of signed)for(let k=-hs[i];k<=hs[i];k++){
   const t=s+k*ds[i],w=v+Math.abs(k)*eps[i];
   if(w<(next.get(t)??Infinity))next.set(t,w);
  }
  for(const s of S)for(let k=0;k<=hs[i];k++)b.add(s+k*ds[i]);
  signed=next;S=b;
 }
 let rhs=0;
 for(const [s,w] of signed){
  const lb=Math.max(0,n-w);
  if((dif.get(s)||0)<lb)throw Error("loss triangle inequality");
  rhs+=lb*lb;
 }
 if(rhs>E||((g%2)?(g-1)*n*n+g*n:g*n*n-n)<E)throw Error("wrong bound");
 if(4*E<(2*S.size*Math.max(0,2*n-L)**2-4*n*n))throw Error("signed Jensen");
 return {n,g,E,rhs,box:S.size,old:Math.max(0,S.size*(n-L)/n)};
}
let checks=0;
for(let a=1;a<512;a++){
 const A=Array.from({length:9},(_,i)=>i).filter(i=>a>>i&1);
 for(let d=1;d<=6;d++)for(let e=d+1;e<=7;e++)for(const hs of [[1,1],[1,2],[2,3]]){check(A,[d,e],hs);checks++;}
}
let A=[0];for(const d of [1,16,256,4096])A=A.flatMap(x=>Array.from({length:5},(_,k)=>x+k*d));
const example=check(A,[1,16,256,4096],[1,1,1,1]);
return {checks,example,lower:example.rhs/(example.n*example.n)};
```

Archive cues: the [two physical skew inverses](https://github.com/eliottcassidy2000/math/commit/e6daef439b52ec3538ba8ebaa9727598ebf4e4aa) suggested replacing a hard local read by a globally preserved quadratic read; the [Erdős #40 CRT swap energy](https://github.com/eliottcassidy2000/math/commit/102bdd76e591df24dc89e6ea29f0462fd7e062ff) suggested retaining both difference signs before merging collisions; the [signed digit separator ledger](https://github.com/eliottcassidy2000/math/commit/c74e9f86ae06e19edd5736620731cfacf23ca7f0) suggested charging a cheapest spelling rather than a formal digit address. The skew-spectrum analogy supplies no external theorem to the energy identity.
