# One return polynomial ranks Frobenius necklaces with a trace bit

A chosen normal basis identifies q-power Frobenius on finite points of F_(q^D) with rotation of length-D digit words. The [two-transition threshold automaton](https://github.com/eliottcassidy2000/math/blob/9a45eb6faf36a865b7e9443c70ec04706c58dbaa/research/projective_frobenius_compact_actual_bank_via_normal_basis_necklace_rank_20261214.md) ranks primitive rotation classes of length d|D via Möbius inversion of matrix traces. We replace its successive matrix powers with one scalar recurrence, and preserve the rank method if a single additive trace bit is specified in characteristic two.

**Scope and cost.** For a length-d threshold over q digits, the rank query uses \(O(d^2+d\log q)\) arithmetic operations; the unsigned case uses \(O(d^2)\). Store \(O(d)\) integers of \(O(d\log(2q)+d\log d)\) bits. Binary search gives the corresponding unranker, including when only trace-zero or only trace-one orbits are allowed. This improves the matrix-power implementation above, not the classical general-purpose necklace-ranking bound of [Sawada–Williams](https://www.socs.uoguelph.ca/~sawada/papers/ranking.pdf). Normal basis and a digit labeling are supplied. We do not enumerate the bank or find a normal basis here.

## A rank-one reset

For each threshold state i in the cited automaton, the least legal digit \(B_i\) advances to state \(f(i)\). Every larger digit returns to 0. Smaller digits are rejected. Under a weight \(\chi(a)\) attached to reading digit a, define \(p_i=\chi(B_i)\), \(w_i=\sum_{a>B_i}\chi(a)\), and use row-to-column transitions:
\[
 A=P+w e_0^\top,\qquad P_{i,f(i)}=p_i,
\]
with all other entries of P zero. This is still valid if \(f(i)=0\); the two contributions then add in the same slot. Use the ordinary prefix failure function to obtain B and f in linear time: at state i its proper shorter suffix candidates are exactly the suffix candidates at the failure of i. Copy their best digit/advance and compare the one new candidate \(t_i\). A full-length completion is not an advance to a stored state, but can still increase the maximum digit.

For every directed cycle C of f let \(\ell_C=|C|\), \(\omega_C=\prod_{i\in C}p_i\). Tree states contribute unit factors, so
\[
 \det(I-zP)=\prod_C(1-\omega_C z^{\ell_C}).
\]
The determinant lemma over formal power series yields
\[
 \det(I-zA)=\det(I-zP)\,(1-zW(z)),\quad
 W(z)=\sum_{k\ge0} z^k
 \left(\prod_{j<k}p_{f^j(0)}\right) w_{f^k(0)}.
\]
If the orbit of 0 has preperiod \(\mu\), period \(\lambda\), and cycle product \(\omega\), put \(Q(z)=(1-\omega z^\lambda)(1-zW(z))\). It is a polynomial of degree at most \(\mu+\lambda\le d\), constructed by one scan of the distinct orbit states. The coefficient sequence follows from
\[
 \operatorname{tr}(A^n)=
 \sum_{\ell_C\mid n}\ell_C\omega_C^{n/\ell_C}
 -\lambda[\lambda\mid n]\omega^{n/\lambda}
 +[z^n]\frac{-zQ'(z)}{Q(z)}.
\]
For the last term, \(u_n=-nQ_n-\sum_{j=1}^{n-1}Q_j u_{n-j}\), because \(Q_0=1\). Exact division by d after Möbius inversion returns the threshold rank. Thus one small polynomial and the functional-cycle list replace all the d×d matrix powers. This is an exact transfer of the diagnostic from the [archived metagraph zeta](https://github.com/eliottcassidy2000/math/blob/52d1bbe402dacc028d4b2d056d2912f2b3152cbb/07-reflections/the-metazeta-ihara-zeta-of-the-metagraph-cycle-rank-is-the-staircase-opus-20260630.md): subtract the known cycle factors before expanding the return series. It is not a claim that the two zeta functions are identical.

## Count actual threshold orbits of either trace

Assume \(q=2^s\), with binary digit addresses coming from an F₂-basis of F_q. Let β be the normal element for K/F_q and \(c=\operatorname{Tr}_{K/F_q}\beta\ne0\). For an e-block repeated to fill D positions, its point has relative trace \((D/e)c\sum_{i=1}^e a_i\). Thus for a specified binary linear character of the relative trace (including absolute trace) one can use a digit sign \(\chi(a)=(-1)^{\ell(ca)}\). If D/e is even, replace χ by 1 in the e-term. In particular a period-d point with D/d even has zero relative trace, regardless of address.

Let \(A_0\) be the unweighted matrix and \(A_1\) the signed matrix using χ. For e|d, the e-block contributes the sign of the **full D-coordinate point**. All accepted periodic e-blocks are enumerated by the corresponding trace, with a unique automaton state over the indexed start as in the threshold proof. The signed primitive rank is
\[
 S(t)=d^{-1}\sum_{e\mid d}\mu(d/e)\operatorname{tr}\bigl(A_{(D/e)\bmod 2}^{e}\bigr).
\]
With unweighted primitive rank R(t), the trace-bit ranks are \((R(t)\pm S(t))/2\). This uses the sign on the repeated block before inversion; weighting just the e-block in the terms with D/e even is incorrect. To sum signs over digits larger than \(B_i\), decompose the interval into dyadic blocks. A free bit in the character mask kills the block sum; otherwise it is the signed block size. This needs only \(O(\log q)\) operations per state. For a fixed number of simultaneous bits, ordinary Fourier inversion uses the same recurrence once per joint character. No canonical chart or basis-independent rank is asserted.

## Replay

The replay compares all small threshold answers to explicit primitive rotation classes, checking both the ordinary and signed ranks and the collapse after doubling D. The signed tests use every bit character in the binary alphabets of sizes 2 and 4; size 3 tests the unsigned machinery. It finishes with 52,278 exact checks.

```js
const mob=n=>{let s=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return s;};
function transitions(t){
 const d=t.length,pi=Array(d).fill(0),B=[],F=[];
 for(let i=1;i<d;i++){let j=pi[i-1];while(j&&t[j]!==t[i])j=pi[j-1];pi[i]=j+ +(t[j]===t[i]);}
 for(let j=0;j<d;j++){
  const p=j?pi[j-1]:-1;
  let b=p>=0?B[p]:-1,k=p>=0?F[p]:0;
  if(t[j]>b){b=t[j];k=j+1===d?0:j+1;}
  else if(t[j]===b&&j+1<d)k=j+1;
  B.push(b);F.push(k);
 }
 return {B,F};
}
function parity(x){let s=1n;for(;x;x&=x-1n)s=-s;return s;}
function prefix(N,mask){
 if(!N)return 0n;
 let a=0n,s=1n;
 for(let i=BigInt(N.toString(2).length-1);i>=0n;i--){
  const bit=1n<<i;if(N&bit){if(!(mask&(bit-1n)))a+=s*bit;if(mask&bit)s=-s;}
 }
 return a;
}
function powerTraces(q,t,mask=0n){
 const {B,F}=transitions(t),d=t.length;
 const p=B.map(b=>parity(BigInt(b)&mask)),w=B.map(b=>prefix(BigInt(q),mask)-prefix(BigInt(b+1),mask)),cycles=[];
 const seen=new Set();
 for(let j=0;j<d;j++)if(!seen.has(j)){
   const path=[],where=new Map();let x=j;
   for(;!seen.has(x);x=F[x]){where.set(x,path.length);seen.add(x);path.push(x);}
   if(where.has(x)){const C=path.slice(where.get(x));cycles.push([C.length,C.reduce((s,i)=>s*p[i],1n)]);}
 }
 let orbit=[],z=0,prod=[1n],ix=new Map();
 for(;!ix.has(z);z=F[z]){ix.set(z,orbit.length);orbit.push(z);prod.push(prod.at(-1)*p[z]);}
 const mu=ix.get(z),lam=orbit.length-mu,omega=prod.at(-1)*prod[mu];
 const Q=Array(d+1).fill(0n);Q[0]=1n;Q[lam]-=omega;
 for(let k=0;k<orbit.length;k++){
  const x=prod[k]*w[orbit[k]];
  Q[k+1]-=x;if(k<mu)Q[k+lam+1]+=omega*x;
 }
 const U=Array(d+1).fill(0n),tr=U.slice();
 for(let n=1;n<=d;n++){
  U[n]=-BigInt(n)*Q[n];for(let j=1;j<n;j++)U[n]-=Q[j]*U[n-j];
  tr[n]=U[n];for(const [l,a] of cycles)if(n%l===0)tr[n]+=BigInt(l)*a**BigInt(n/l);
  if(n%lam===0)tr[n]-=BigInt(lam)*omega**BigInt(n/lam);
 }
 return tr;
}
function ranks(q,t,D=t.length,mask=0n){
 const d=t.length;if(D%d)throw Error("degree");
 const a=powerTraces(q,t), b=mask?powerTraces(q,t,mask):a;
 let count=0n,signed=0n;
 for(let e=1;e<=d;e++)if(d%e===0){
    let m=BigInt(mob(d/e));count+=m*a[e];signed+=m*((D/e)%2?b[e]:a[e]);
 }
 if((count+signed)%BigInt(2*d)||(count-signed)%BigInt(2*d))throw Error("division");
 return [(count+signed)/BigInt(2*d),(count-signed)/BigInt(2*d)];
}
let checks=0;
for(let q=2;q<=4;q++)for(let d=1;d<=8&&q**d<=6000;d++){
 const words=Array.from({length:q**d},(_,i)=>i.toString(q).padStart(d,"0"));
 const P=words.filter(w=>{for(let i=1;i<d;i++)if(w>=w.slice(i)+w.slice(0,i))return false;return true;});
 for(const mask of q===3?[0n]:Array.from({length:q},(_,i)=>BigInt(i))){
  let even=P.filter(w=>w.split("").reduce((s,x)=>s*parity(BigInt(x)&mask),1n)===1n).length, odd=P.length-even, pos=0;
  for(const w of words){
   const t=w.split("").map(Number),v=ranks(q,t,d,mask);
   if(v[0]!==BigInt(even)||v[1]!==BigInt(odd))throw Error("histogram");
   const z=ranks(q,t,2*d,mask);
   if(z[0]!==BigInt(even+odd)||z[1]!==0n)throw Error("degree collapse");
   if(P[pos]===w){pos++;if(t.reduce((s,x)=>s*parity(BigInt(x)&mask),1n)===1n)even--;else odd--;}
   checks+=2;
  }
 }
}
console.log(checks);
```
