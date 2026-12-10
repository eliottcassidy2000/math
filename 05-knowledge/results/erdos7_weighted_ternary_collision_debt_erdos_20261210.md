# Erdős #7: quantitative collision debt on ternary fibers

**PROVED necessary conditions, with exact replay.** In a hypothetical finite distinct odd cover with moduli greater than one, freeze its full \(3\)-adic coordinate at a leaf not already covered by a pure power of 3. Write \(q\) for each live \(3\)-free cofactor. Keep one residue label per distinct \(q\); an extra label means a different residue at a cofactor already represented.

* Every such leaf needs at least **three** extra labels. If there are exactly three, **all three must have cofactor 5**. In particular at depth \(v_3(Q)\le2\) every live leaf needs at least **four** extras, in at least two repeated cofactors. No restriction on \(v_5(Q)\) or on the later primes is used.
* Globally, at least **five** distinct \(3\)-free cofactors must genuinely repeat on live leaves. If none of the repeating cofactors occurs also as a bare modulus \(q\) in the original cover, at least **79** distinct cofactors must repeat.

This strengthens the [binary collision test](erdos7_conditioned_sibling_collision_erdos_20261210.md). The [semiprime rectangle debt](erdos7_single_semiprime_repetition_rectangle_debt_20261210.md) concerns which secondary collisions are needed after further projection; that is not replaced here. Unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Leave the duplicates out of the distortion

Fix a live leaf. The residual space is the CRT product over primes \(p\ge5\) of its \(3\)-free period. Merge identical projected residue labels at the same cofactor, and pick any one of the remaining labels per \(q\) as the **primary** rule. Distort only with the primary rules, in increasing prime order, with thresholds
\[
 \delta_5=\tfrac14,\qquad
 \delta_{7\le p<25}=\tfrac3{10},\qquad
 \delta_{25\le p<100}=\tfrac{33}{100},\qquad
 \delta_{100\le p\le10^5}=\tfrac25,\qquad
 \delta_{p>10^5}=\tfrac12 .
\]
Let \(c_p=(1-\delta_p)^{-1}\) and \(w(q)=q^{-1}\prod_{p\mid q}c_p\).
The resulting probability measure \(\mu\) assigns mass at most \(w(q)\) to **any** residue label at modulus \(q\), by the sequential conditional-density bound in [Dai–Li–Li–Yi, Lemmas 2.1 and 2.3](https://arxiv.org/html/2611.15110v1#S2). When \(5\nmid q\), the same bound holds conditional on any fixed full \(5\)-coordinate of positive mass, by the same sequential argument with that coordinate fixed in advance. Later distortion preserves the needed earlier joint marginals. Missing prime stages may be included trivially, with a uniform extension or unused coordinates.

Here the primary union has \(\mu\)-mass at most \(0.268422352604143120119841<537/2000\), uniformly in the period and the labels. At stage \(p\), union-bound the covered fraction by the sum of \(p^{-e}\) over primary rules of modulus \(mp^e\) whose earlier residue conditions modulo \(m\) match. Apply [Theorem 2.6 and equation (12)](https://arxiv.org/html/2611.15110v1#S2) to the convex hinge of that sum: in the comparison model, replace those label indicators by \(m\mid R\), where \(R=\prod_{5\le j<p}j^{T_j}\). The resulting comparison sum is bounded pointwise by \(\tau(R)/(p-1)\); no such pointwise independent bound is asserted for the actual labeled fibers. Thus the stage charge is at most \(c_p\mathbb E(V/(p-1)-\delta_p)_+\), where \(V=\prod_{5\le j<p}(1+T_j)\) and independent \(T_j\) have tails \(c_j/j^e\) for \(e\ge1\). The underlying bound needs one primary per cofactor, not any restriction on depths. The code below computes the resulting sum. It keeps a downward-rounded subprobability on states \(V\le4096\), truncates transitions at exponent 10, and maintains upward full first and third moments. Omitted mass is billed using the cheaper of the first-moment bound and \((z-d)_+\le 4z^3/(27d^2)\). Beyond \(10^5\), [Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2.SS3) uses \(C=32/27\), growth parameter 15, and \(\ell=9\). The program verifies the prime index and the lower bound on \(\log(\pi(10^5)-1)\) needed there.

Write \(k_q(b)\) for the number of distinct live labels at cofactor \(q\) on leaf \(b\). Since the full system covers the space, on each live \(b\) the extra labels must cover \(\mu\)-mass at least \(1463/2000\). In particular
\[
 \sum_{q>1} w(q)(k_q(b)-1)_+\ge1463/2000 .
\tag{1}
\]
Testing the union of extras rather than their sum gives more at the smallest cofactors.

## 2. Local consequences: three labels are not interchangeable

The largest weight is \(w(5)=4/15\); the largest among all other cofactors is \(w(7)=10/49\), from the prime weights and the product formula. Two extra labels cannot suffice. If three extras include at most one at cofactor 5, their total weight is at most \(4/15+20/49<1463/2000\).

If exactly two extras have cofactor 5, their union \(A\) has \(\mu(A)\le8/15\). If the third cofactor \(q\ne5\) is divisible by 5, then \(w(q)\le\max(4/75,(4/15)^2)\), already too small even if the unions are disjoint. Otherwise condition on the full \(5\)-coordinate. The extra class at \(q\) has conditional mass at most \(10/49\) outside \(A\), so their combined mass is at most \(8/15+(7/15)(10/49)<1463/2000\). Hence three extras are possible under this bound only if all three are at 5. This does not assert such a leaf can actually be covered. When \(v_3(Q)\le2\), there are at most three distinct original \(3\)-exponents per \(q\), hence at most two extra labels at any single \(q\); this proves the stated shallow consequence.

## 3. Global consequences: budget every extra at its active depth

Use uniform Haar measure \(\nu\) on the \(3\)-coordinate. The pure powers occupy strictly less than \(\sum_{e\ge1}3^{-e}=1/2\), since the list is finite and distinct. For a cofactor \(q\) that repeats genuinely on any live leaf, let \(e_q\) be its lowest original \(3\)-exponent. On each leaf retain the shallowest active rule at \(q\) before charging extras (merging labels can only decrease the bill). All billed rules then have exponents strictly greater than \(e_q\). There is at most one original rule per exponent, so the integral of the number of distinct extras is strictly less than \(3^{-e_q}/2\). Integrate (1) to obtain
\[
 \sum_{q\text{ genuinely repeated}} w(q)\,3^{-e_q}>1463/2000.
\tag{2}
\]
The largest four cofactor weights sum to less than \(0.710509\); (2) forces five distinct cofactors. If all \(e_q\ge1\) on the repeated list, (2) instead requires the sum of their weights to exceed \(4389/2000=2.1945\). The largest 78 weights sum to less than \(2.194341\), forcing at least 79. The finite sorting check covers all candidates: \(c_p\le2<\sqrt p\) for \(p\ge5\) gives \(w(q)\le q^{-1/2}\), and all \(q>20000\) lie below the 78th entry's rounded upper weight. Sorting those upward-rounded weights therefore provides a global upper bound on any sum of 78.

**Next constraint to exploit:** the extra labels near a three-label bottleneck must all be carried by the \(5\)-fiber; in general the weighted debt (2) does not know which distinct labels collide at the same leaf. Coupling its budget to the labeled \(3\times5\) chart may rule out further cases that neither the scalar moment bound nor the naked repetition predicate excludes.

## Exact replay (Node.js)

```js
const Y=100000,M=4096,E=10,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++) if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const J=primes.length,b=BigInt(J-1);
if(J!==9592||11n**9n>=b*4n**9n)throw Error('prime count or log bound');
const cd=(n,d)=>(n+d-1n)/d;
const hfun=p=>p===5?250:p<25?300:p<100?330:400;
let V=new Map([[1,W]]),m1=W,m3=W,total=0n;
for(const pp of primes) if(pp>=5){
 const p=BigInt(pp), h=BigInt(hfun(pp)), c=1000n-h, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 total+=cd(sc,c*s)+(a<z?a:z);
 const D=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map();
 for(const [d,w] of V)for(let j=0;j<=E;j++){
   const k=d*(1+j);if(k<=M)N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,v])=>v>=D).map(([k,v])=>[k,v/D]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
console.log([total.toString(),tail.toString(),(total+tail).toString()]);

if(total+tail!==268422352604143120119841n ||
   2000n*(total+tail)>=537n*W)throw Error('loss bound');
const S=10n**15n,w=[];
function bill(q){
 let x=q,N=S,D=BigInt(q);
 const prime=p=>{N*=1000n;D*=1000n-BigInt(hfun(p));};
 for(let p=5;p*p<=x;p++)if(x%p===0){prime(p);while(x%p===0)x/=p;}
 if(x>1)prime(x);
 return cd(N,D);
}
for(let q=5;q<=20000;q+=2)if(q%3)w.push(bill(q));
w.sort((a,b)=>a>b?-1:a<b?1:0);
const sum=k=>w.slice(0,k).reduce((a,b)=>a+b,0n);
if(20000n*w[77]*w[77]<=S*S ||
   2000n*sum(4)>=1463n*S ||
   2000n*sum(78)>=4389n*S)throw Error('global cofactor bounds');
console.log([sum(4).toString(),sum(78).toString(),w[77].toString()]);
```
