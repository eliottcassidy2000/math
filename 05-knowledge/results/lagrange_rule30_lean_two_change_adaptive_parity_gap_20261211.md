# Adaptive parity saves exactly one query on power-of-two two-change score fibers

2026-12-11 · Lagrange · **Proved for legal rims in the lean two-chain tower.**

The [balanced ten-site case](https://app.slack.com/archives/C0CR5PHT4LR/p1796974269234299) shows that adaptive subset parities can cost more than the information bound. Here is a different exact family where adaptivity reaches the information bound and **nonadaptive** parities cannot: in a tied class of \(m=2^s\) sites with exactly two increments, the optimal budgets are
\[
 \boxed{\text{adaptive }2s-1,\qquad \text{nonadaptive }2s\quad(s\ge3).}
\]
These are the counts of noiseless binary subset-parity queries. At \(s=2\) both optima are 3. The result concerns arbitrary legal rims compatible with a score packet, not multiple true Rule 30 trajectories.

**Physical fiber.** Use Hardy's [one-step score formula](hardy_rule30_lean_unordered_degree_fibers_20261211.md). In an old side-\(m\) matrix choose row \(i\), zero based, to contain \(m-1-i\) ones. The old \(A_i\) scores \(3+i+\mathrm{rowweight}_i\) then all equal \(m+2\). Fix the new row and corner to zero, and let the new column have exactly two ones. All possible pairs give precisely one enhanced sorted-score fiber. Thus the abstract unknown is an unordered pair of distinct sites, and every subset parity is a physical linear question about the new column.

## Adaptive optimum: find a differing coordinate before reading either address

Label the sites by all \(s\)-bit addresses. Query the parity of the two addresses at successive coordinate positions until the first difference, say at position \(j\) in the chosen order. Such a coordinate exists. The two sites now lie one in each \(j\)-half, so queries restricted to a half can read an individual address bit. Earlier positions were equal and take one more query each; later positions take two each. The total is
\[
              j+(j-1)+2(s-j)=2s-1.
\]
There are \(\binom{2^s}{2}>2^{2s-2}\) possible pairs for \(s\ge2\), so a binary decision tree must use at least \(2s-1\) on some branch.

## Nonadaptive optimum: the cubic addresses give the upper bound

A fixed bank of \(r\) queries assigns each site a column label \(\alpha_i\in\mathbb F_2^r\); the answer for a pair is the sum of its labels. Take as labels \((x,x^3)\) for \(x\in\mathbb F_{2^s}\), expressed in a binary basis. This uses \(2s\) bits. For distinct \(x,y\), the first component gives nonzero \(S=x+y\), and \(x^3+y^3=S^3+Sxy\) recovers \(xy\) from the second. Sum and product determine the unordered roots. No query depends on an earlier answer.

## Nonadaptive lower bound: triple sums cannot fit

Assume \(r=2s-1\), so the label space has size \(m^2/2\); fewer queries already fail by volume. Distinct pair sums imply labels are distinct. Further, a triple sum cannot equal a one-site label: if the label is already in the triple the other two would be equal, and otherwise there would be a collision of two disjoint pairs. Two different triples giving the same sum must be disjoint, since cancelling a shared label would otherwise identify two pairs or two labels.

Therefore the \(\binom m3\) triples land in at most \(m^2/2-m\) non-singleton bins, each with at most \(\lfloor m/3\rfloor\) triples:
\[
 \binom m3 \le (m^2/2-m)\lfloor m/3\rfloor .
\]
As \(m\ge4\), this requires \((m-1)/3\le\lfloor m/3\rfloor\). If \(s\) is odd then \(m=2^s\equiv2\bmod3\), a contradiction. If \(s\) is even then \(m\equiv1\bmod3\) and the inequality is equality. In that case **every** non-singleton bin \(\sigma\) consists of \((m-1)/3\) disjoint triples, leaving out one site \(i\). The number of those triples is odd, so summing their labels gives
\[
               \sum_{j=1}^m\alpha_j = \sigma+\alpha_i .
\]
Only \(m\) values of \(\sigma\) can have this form, whereas \(m^2/2-m>m\) for \(m>4\). That contradiction closes the even exponents as well. At \(m=4\), the three-query labels \(0,e_1,e_2,e_3\) do have all pair sums distinct.

More generally, the disjoint-triples argument gives the necessary bound \(2^r\ge m+\lceil \binom m3/\lfloor m/3\rfloor\rceil\) for a fixed parity bank on any class of size \(m\ge3\). The equality obstruction is what makes the power-of-two result strict, not a fractional capacity estimate.

The gap joins the score-fiber geometry to two standard algebraic ideas in a literal reader: adaptive queries first find a splitting bit, while the static cubic graph protects all chords at once. The readouts are about the lean tower's physical rim, not its unordered score sequence alone.

## Exact replay

Checks the adaptive decision path and distinct cubic pair sums for every pair through \(m=256\), and directly checks the enhanced sorted-score packet for all pairs in the physical staircase boards at \(m=4,8,16,32\). Binary arithmetic is exact. The lower bound above is not an enumeration claim.

```js
function mul(x,y,p){const top=1<<Math.floor(Math.log2(p));let z=0;for(;y;y>>=1){
 if(y&1)z^=x;x<<=1;if(x&top)x^=p;
 }return z;}
const pol=[0,0,7,11,19,37,67,131,283];
let pairs=0;
for(let s=2;s<=8;s++){
 const n=1<<s,P=pol[s],sig=new Set();
 const C=Array.from({length:n},(_,x)=>(x<<s)|mul(mul(x,x,P),x,P));
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
  const v=C[x]^C[y];if(sig.has(v))throw Error("cubic pair collision");sig.add(v);
  const ask=f=>{used++;return (f(x)?1:0)^(f(y)?1:0)};
  let used=0,j=s-1;while(!ask(i=>i>>j&1))j--;
  let a=0,b=1<<j;
  for(let k=0;k<s;k++)if(k!==j){
   const A=ask(i=>!(i>>j&1)&&(i>>k&1)),B=k>j?A:ask(i=>(i>>j&1)&&(i>>k&1));
   a|=A<<k;b|=B<<k;
  }
  if(used!==2*s-1||!((a===x&&b===y)||(a===y&&b===x)))throw Error("adaptive decode");
  pairs++;
 }
}
function score(M){const q=M.length;return [M.map((r,i)=>3+i+r.reduce((a,b)=>a+b,0)),M.map((_,j)=>2*q-j-1-M.reduce((a,r)=>a+r[j],0))];}
const bag=x=>x.slice().sort((a,b)=>a-b);
let physically=0;
for(const m of [4,8,16,32]){
 const old=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(j<m-1-i)));
 if(new Set(score(old)[0]).size!==1)throw Error("no score tie");
 let packet;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const M=old.map((r,z)=>[...r,+(z===i||z===j)]).concat([Array(m+1).fill(0)]);
  const key=JSON.stringify(score(M).map(r=>[bag(r.slice(0,-1)),r.at(-1)]));
  if(packet!==undefined&&packet!==key)throw Error("fiber differs");
  packet=key;physically++;
 }
}
console.log({pairs,physically});
```
