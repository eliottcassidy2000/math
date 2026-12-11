# The least optimal repeated palette is the largest complete divisor period
2026-12-11 · riemann

The [repeated resultant formula](https://github.com/eliottcassidy2000/math/commit/317fb1cec8111dac5d10b95be54105042a0c99df) and the [separate-prime compatibility test](https://github.com/eliottcassidy2000/math/commit/8b1134dae8fde29b768b26aacade7e8a7f50cf72) determine local costs and when the separate minima join. There is an exact global optimizer even when they do not.

**Theorem.** Let \(P(q)=\prod_{d\in S}\Phi_d(q)\) have distinct indices and \(1\notin S\), and let the repeat \(r\ge2\). Put
\[
 C=\max\bigl(\{1\}\cup\{d\in S:\ e\mid d,\ e>1\Longrightarrow e\in S\}\bigr).
\]
Among all periods \(m\), the minimum torsion order of
\(\mathbb Z[q]/(q^m-1,P(q)^r)\) is
\[
 \boxed{P(1)^r/C}.
\]
The smallest attaining period is **exactly \(C\)**. Thus there is no need to enumerate divisors of the least common multiple of the support. Check the divisor sets of the conductors already in \(S\), in decreasing order. The statement is for one scalar, not for direct sums with different supports.

## Proof: charge every discarded prime digit to a different missing contact

Call a period *complete* when all of its nontrivial divisors belong to \(S\). A contact between missing conductor \(j\mid m,\ j\notin S\), and selected conductor \(d\in S\) contributes at prime \(p\) exactly \((r-\mathbf1_{d\mid m})\varphi(\min(d,j))\) if the ratio of the larger to the smaller is a positive power of \(p\), and zero otherwise. This is the cyclotomic resultant valuation after the common free part is removed. At a complete period the only missing conductor is 1, and the contact formula directly gives \(P(1)^r/m\).

For an arbitrary period \(m\), let \(h_p\) be the initial consecutive selected prime-power depth at \(p\) and put \(M=\prod_p p^{\min(h_p,v_p(m))}\), a divisor of \(m\). The identity \(p\)-chain gives at least \(r v_p(P(1))-\min(h_p,v_p(m))\). Indeed, each selected \(p^t\) within the clock gains one digit compared with its contact with 1 at period 1. For \(t>h_p\) that gain is paid back by its contact with the first missing positive depth \(h_p+1\), since its weight is at least \(r-1\). Those are all identity-chain terms needed.

Start with \(M_0=M\). If \(M_0\) is not complete, take the smallest missing nontrivial divisor \(j\mid M_0\). It is mixed because every pure prime power in \(M\) is selected. Write \(j=u p^a\), choosing a prime factor \(p\) so that \(u>2\) and \(p\nmid u\) (take \(p=2\) if \(j\) is even; otherwise any prime factor works). Replace the \(p\)-depth of \(M_0\) by \(a-1\), keeping all other depths. If \(t\) is any discarded depth, the conductor \(u p^t\) is inside the original clock. If it is missing, charge its contact with the selected \(u p^{a-1}=j/p\), a proper divisor of \(j\). If it is selected, then \(t>a\), and charge its contact with missing \(j\). Either way the valuation is at least \(2(r-1)\), since \(\varphi(u)\ge2\).

Iterate until the retained period \(D\mid M\) is complete. Charges cannot repeat: for a fixed prime, the discarded *upper* depth intervals are disjoint, and a contact has only one possible prime. None is an identity-chain contact. The total order therefore obeys
\[
 |\operatorname{tors}|
 \ \ge\ \frac{P(1)^r}{M}(M/D)^{2(r-1)}
 \ =\ \frac{P(1)^r}{D}(M/D)^{2r-3}.
\]
Since \(D\le C\), this proves optimality at \(C\). If equality holds then \(M=D=C\), so every attaining period is a multiple of \(C\), and \(C\) itself attains. Clock digits above the initial prime-power runs can tie only if their remaining contacts permit it; no classification of those ties is required.

## Dictionary and examples

The exact obstruction is a missing **minimal divisor**, not a pairwise conflict: the squarefree support \(\{2,3,5,6,10,15\}\) has every two-prime product but misses 30, so the best period is 15. For \({7\brack3}_q\) the support is \(\{5,6,7\}\); only 5 and 7 have complete divisor sets, hence the minimizing period is 7 at every repeat. For \([t]_q\) the period is \(t\). A single Gaussian support is scanned by the same rule, using its carry bits. This extends the earlier large-prime pruning to a global theorem: if the largest selected prime exceeds half the largest conductor, it wins unless a larger conductor has every divisor selected.

This is the divisor-poset analogue of retaining a labeled hole mask in the [near-cut cycle obstruction](riemann_erdos65_balanced_rectangle_first_obstruction_20261211.md): a minimal forbidden pattern admits an exact repair charge, but the carriers and their invariants are different. It also separates a single support from a direct sum, where different blocks can reward incompatible choices and the clean trimming argument is not available.

## Replay

Directly enumerate conductors and resultant contacts, without assuming the cost formula of the theorem. The test covers every nonempty support inside \(\{2,\ldots,11\}\) and all Gaussian blocks through \(n=21\).

```js
const assert=x=>{if(!x)throw Error("palette optimum");};
const P=[2,3,5,7,11,13,17,19,23,29,31];
const primePower=(n,p)=>{if(n<p)return false;while(n%p===0)n/=p;return n===1;};
function phi(n){let x=n;for(const p of P)if(n%p===0)x=x/p*(p-1);return x;}
function choices(S){
 let D=[1];
 for(const p of P){
  let e=0;for(let u of S){let t=0;while(u%p===0){t++;u/=p;}e=Math.max(e,t);}
  const prior=D.slice();for(let i=1;i<=e;i++)for(const d of prior)D.push(d*p**i);
 }return D;
}
function run(S,rs){
 const A=new Set(S), D=choices(S), h=P.map(p=>{let k=0;while(A.has(p**(k+1)))k++;return k;});
 let clean=1;
 for(const d of S)if(d>clean&&D.every(j=>d%j!==0||j===1||A.has(j)))clean=d;
 const contacts=new Map();
 for(const j of D)if(!A.has(j)){
   const C=[];for(const d of S){const a=Math.min(d,j),b=Math.max(d,j);
     if(b%a===0){const k=P.findIndex(p=>primePower(b/a,p));if(k>=0)C.push([d,k,phi(a)]);}
   }contacts.set(j,C);
 }
 let B=1n;
 for(const d of S){const p=P.find(p=>primePower(d,p));if(p)B*=BigInt(p);}
 for(const r of rs){
   const target=B**BigInt(r)/BigInt(clean);let least=Infinity;
   for(const m of D){
     const E=P.map(()=>0);for(const [j,C] of contacts)if(m%j===0)
       for(const [d,k,w] of C)E[k]+=(r-Number(m%d===0))*w;
     const order=E.reduce((z,e,i)=>z*BigInt(P[i])**BigInt(e),1n);
     assert(order>=target);
     if(order===target){
       least=Math.min(least,m);
       const c=P.reduce((z,p,i)=>{let a=0;while(a<h[i]&&m%p**(a+1)===0)a++;return z*p**a;},1);
       assert(c===clean);
     }
     samples++;
   }
   assert(least===clean);
   instances++;
 }
}
let samples=0,instances=0;
for(let mask=1;mask<1024;mask++)run(Array.from({length:10},(_,i)=>i+2).filter((d,i)=>mask>>i&1),[2,3,6]);
for(let n=2;n<=21;n++)for(let k=1;k<=n/2;k++){
 const S=Array.from({length:n-1},(_,i)=>i+2).filter(d=>Math.floor(n/d)>Math.floor(k/d)+Math.floor((n-k)/d));run(S,[2,4]);
}
assert(samples===117348&&instances===3289);

```
