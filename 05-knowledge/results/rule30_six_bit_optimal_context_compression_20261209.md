# Rule 30: optimal six-bit context compression and the last OR gate

**PROVED:** six fixed derivative bits are necessary and sufficient at time three; order three is necessary and sufficient in that derivative model. At every depth, the last two context bits admit direct readout by two order-\(t\) derivatives, and their fixed raw-query cost is exactly \(3\cdot2^{t-1}\). **FINITE-EXACT:** at depth three the unchanged first jet needs three further bits, and complete context recovery takes twelve fixed or seven adaptive raw samples. These are arbitrary-context observation results, not seeded prediction results.

**Inheritance.** Replace the [fifteen pair tests and two third-order repairs](rule30_cusp_axes_fifteen_comparison_dictionary_20261209.md) instead of encoding them one by one. The same distinction between a fixed bank and a routed observer is useful in [THM-4013](../../01-canon/theorems/THM-4013-rule30-depth-fifteen-history-failure-and-adaptive-routed-repair.md), but the input sets and kinds of queries differ. Use the left-permutive triangular chart from [THM-3463](../../01-canon/theorems/THM-3463-rule30-mealy-section-suffix-parity-current-and-complexity-boundary.md). Our coordinate Boolean jets are not THM-3476's [transverse Hasse jets](../../01-canon/theorems/THM-3476-rule30-depth-four-transverse-jet-barrier-and-slack-pascal-atlas.md); increasing orders in the two models have separate proofs. As in a marked tournament, a short separating profile is not an isomorphism of unmarked objects and does not retain free choice of the observation frame.

## Six derivative bits, with a closed decoder

The local rule is \(x\oplus(y\lor z)\). Write the \(t\)-step cone as \(x_0+G_t(x_1,\ldots,x_{2t})\), with arithmetic in \(\mathbb F_2\) and OR denoted by \(\lor\). A probe \(D_S\) takes the XOR of all \(G_t\) values obtained by flipping subsets of the sites in \(S\). At time three let \(a,b,c,d,e,f\) denote the sites \(1,\ldots,6\), and \(h=e\lor f\). Substitution of the local rule gives
\[
G_3=c+(1+c+d)h+a\big(1+c+d+cd+(1+c+d)h\big)
                 +b(1+c+cdh)+ab.
\]
Retain only \(u=(D_1,D_2,D_{13},D_{14},D_{135},D_{136})G_3\). Its inverse is triangular:
\[
\begin{aligned}
 f&=1+u_5, &e&=1+u_6, &h&=e\lor f,\\
 d&=1+u_3+h,&c&=1+u_4+h,\\
 b&=1+u_1+c+d+cd+(1+c+d)h,
 &a&=1+u_2+c+cdh .
\end{aligned}
\]
This is a bijective six-bit chart, not an encoding that uses side information at the decoder. Six is the information lower bound for 64 inputs even with adaptive binary probes; the inherited size-three fibers show that derivatives of order at most two alone cannot suffice, even adaptively or after arbitrary recombination. This reduces the old 24-bit snapshot (value, 6 singles, 15 pairs, 2 repairs) to 6. Retaining the raw value is a different constraint. It has 40 ones, so it cannot be one coordinate of a bijective six-bit chart; with it required, seven bits suffice by adjoining it.

If the whole first jet is already installed and must be kept (value and six singles), no pair probes are needed: append \(D_{135},D_{136},D_{156}\), with \(D_{156}G_3=1+c+d\). A seven-point first-jet fiber forces at least three additional binary replies. The replay checks the optimum and gives all choices using only second- or third-order probes: independently replace \(135\) by \(145\) or \(136\) by \(146\). These also explain why an economical replacement can be entirely different from a repair of the old quotient.

## Why the third derivatives recover the two last sites

In fact,
\[
G_t(z,e,f)=A_t(z)+H_t(z)(e\lor f),\qquad z=(x_1,\dots,x_{2t-2}).
\]
At \(t=1\) this has \(H_1=1\). For the induction, put \(u=x_{2t-3}\) and \(v=x_{2t-2}\). After the first step the last two outputs are
\(u+(v\lor e)\) and \(v+(e\lor f)\). Their OR depends on \(e,f\) only through \(h=e\lor f\): at \(v=0\) it equals \(u\) for \(h=0\) and 1 for \(h=1\); at \(v=1\) it equals 1 for \(h=0\) and \(1+u\) for \(h=1\). Thus it changes with \(h\) exactly when \(u=v\). Earlier outputs do not depend on \(e,f\).

Consequently \(H_t=1\) precisely when the last two of the truncated prefix agree initially, again after one step on the shorter prefix, and so on through \(t-1\) comparisons. At stage \(r=0,\ldots,t-2\) the two indices are \(i=2t-3-2r\) and \(i+1\); each evolved output at site \(j\) has the form \(x_j+\) a function strictly to its right, and this comparison uses at most \(x_{2t-2}\). Fixing all even sites in \(z\), the comparisons solve for all odd sites in descending order, uniquely. In particular \(|H_t^{-1}(1)|=2^{t-1}\).

Let \(W=\{1,3,\ldots,2t-3\}\) denote the odd-site set in the prefix. XOR over its coordinate subcube gives \(D_WH_t=1\). Hence
\[
D_{W\cup\{2t-1\}}G_t=1+f,\qquad D_{W\cup\{2t\}}G_t=1+e.
\]
This specializes to \(135,136\), not just a finite coincidence. For direct readout of either suffix bit by a *single* coordinate derivative, order \(t\) is optimal: writing \(S\) for the differentiated prefix sites, the suffix-dependence coefficient must be \(D_SH_t\equiv1\). Each \(S\)-coset must then contain a member of \(H_t^{-1}(1)\), so \(2^{2t-2-|S|}\le2^{t-1}\). At least one suffix derivative is needed as well if the target is an individual suffix bit, since a prefix-only derivative still factors through OR. Equivalently, order \(t\) is sharp for direct coordinate-derivative readout of either suffix bit. (A prefix-only derivative can instead target OR; the preceding count alone only gives order \(t-1\) for that target.)

## Charge for raw evaluations instead of differential bits

In the raw model a query is one \(G_t(w+b)\) at a specified XOR offset \(b\), with \(w\) unknown. A fixed raw bank separating even just the two suffix bits needs at least \(3\cdot2^{t-1}\) queries. For each of the \(2^{2t-2}\) prefixes \(z\), a raw query is either constant in the suffix or singles out one of its four values (the unique mark with \(h=0\)). At least three live queries are needed on each \(z\), since two equality tests cannot distinguish the two remaining marks. Each raw query is live at exactly \(|H_t^{-1}(1)|=2^{t-1}\) prefixes. Double counting proves the bound. The two derivative cubes above share the prefix cube, use exactly that many raw samples, and separate the suffix for arbitrary unknown prefix.

At depth three, the *whole* context can also attain this lower bound: take the twelve masks
\[
0,1,4,5,\quad16,17,20,21,\quad34,35,42,43
\]
with bit \(i-1\) for site \(i\). Their 64 profiles are distinct. For adaptive raw samples the first answer partitions 64 contexts into 40 and 24, regardless of the offset; the larger branch needs at least six further queries. A depth-seven decision tree using only the same twelve offsets exists. The recurrence below constructs it and checks all leaves. Adaptivity is not needed in the derivative model. These comparisons charge for different resources and must not be conflated.

## Exact replay

Run the following as plain JavaScript with Node. It checks only the new finite witnesses and lower-bound counts, by actual three-step evolution on all 64 contexts.

~~~js
const R=n=>Array.from({length:n},(_,i)=>i);
const range=R(64), bank=[0,1,4,5,16,17,20,21,34,35,42,43];
function G(t,w){
  let a=[0,...R(2*t).map(i=>w>>i&1)];
  for(let j=0;j<t;j++)a=a.slice(0,-2).map((v,i)=>v^(a[i+1]|a[i+2]));
  return a[0];
}
const v=range.map(w=>G(3,w));
const wt=n=>n.toString(2).replace(/0/g,"").length;
function D(s,w){
  let y=0;for(let b=s;;b=(b-1)&s){y^=v[w^b];if(!b)return y;}
}
const key=(A,w,read)=>A.map(b=>read(b,w)).join("");
const N=(A,read)=>new Set(range.map(w=>key(A,w,read))).size;
const check=(ok,message)=>{if(!ok)throw Error(message);};
const low=range.filter(s=>wt(s)<=1), higher=range.filter(s=>wt(s)===2||wt(s)===3);
check(N([1,2,5,9,21,37],D)===64,"six derivatives");
const fibers=new Map;
for(const w of range){const k=key(low,w,D);fibers.set(k,1+(fibers.get(k)||0));}
check(Math.max(...fibers.values())===7,"first-jet lower bound");
const repairs=[];
for(let i=0;i<higher.length;i++)for(let j=i+1;j<higher.length;j++)
  for(let k=j+1;k<higher.length;k++){
    const B=[higher[i],higher[j],higher[k]];
    if(N([...low,...B],D)===64)repairs.push(B);
  }
check(JSON.stringify(repairs)===JSON.stringify([[21,37,49],[21,41,49],[25,37,49],[25,41,49]]),"first-jet repair");
const read=(b,w)=>v[b^w];
check(N(bank,read)===64,"fixed twelve raw samples");
check(v.reduce((s,b)=>s+b,0)===40,"raw imbalance");
const memo=new Map;
function tree(S,h){
  if(S.length<=1)return S[0];
  if(S.length>2**h)return null;
  const k=S.join(",")+";"+h;
  if(memo.has(k))return memo.get(k);
  for(const b of bank){
    const L=S.filter(w=>!read(b,w)), U=S.filter(w=>read(b,w));
    if(!L.length||!U.length||L.length>2**(h-1)||U.length>2**(h-1))continue;
    const l=tree(L,h-1),u=tree(U,h-1);
    if(l!==null&&u!==null){const t=[b,l,u];memo.set(k,t);return t;}
  }
  memo.set(k,null);return null;
}
const T=tree(range,7);check(T!==null,"adaptive seven over the same bank");
for(const w of range){
  let t=T,k=0;
  while(Array.isArray(t)){t=t[1+read(t[0],w)];k++;}
  check(t===w&&k<=7,"adaptive decode");
}
console.log("6 fixed derivative bits; 3 extras after unchanged first jet; 12 fixed / 7 adaptive raw values");
~~~

**Next scale.** The full raw-bank optimum at depth three is stronger than the tail theorem. Using the same prefix offsets for all three suffix offsets separates the suffix but need not separate the prefix (59 profiles at depth three); the winning bank retunes the third block. The concrete extension is a compatible family of prefix transversals that keeps the row labels distinguishable while preserving exactly three live suffix comparisons per row. This is a portable distinction between cheap recovery of a marked coordinate and cheap recovery of the full lift.
