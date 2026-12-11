# Adaptive reflected Paley queries attain the optimal leading depth

[Gauss's reflected Paley bank](./gauss_roth_reflected_paley_probe_bank_20261211.md) robustly distinguishes the \(N=(q+1)/2\) squared addresses using opposite nonzero signs. If one may adapt the next reflected offset to the preceding signs, worst-case depth is \(\log_2 N+O(1)\), with leading constant one. An erased sign may be assigned either sign by an adversary. In particular **seven adaptive probes are necessary and sufficient at 131**. This does not reduce the established nonadaptive upper bound of eight there.

For remaining addresses \(S\) of size \(s\), put \(Y(t)=\sum_{A\in S}\chi(t^2-A)\). Gauss's pair character-sum estimates give
\[
 \mathbb E_t Y(t)^2\le s+\epsilon_q s^2,\qquad
 \epsilon_q=(1+2\sqrt q)/q.
\]
The diagonal terms are at most one; each off-diagonal term is bounded above by the displayed epsilon (including the pair with zero address). At any offset at most one address gives an erasure, since that means \(A=t^2\). Therefore an offset with \(|Y(t)|\le\sqrt{s+\epsilon_qs^2}\) leaves at most
\[
 s_{\rm next}\le (s+\sqrt s+\sqrt{\epsilon_q}\,s+1)/2
\]
addresses in either branch, counting that erasure in both branches. Write \(\alpha=\sqrt{(1+\sqrt{\epsilon_q})/2}\). Since \(\alpha\ge1/\sqrt2\), the right side is at most \((\alpha\sqrt s+1)^2\). Hence after \(m\) queries \(\sqrt{s_m}\le\alpha^m\sqrt N+1/(1-\alpha)\). At \(m=\lceil\log_2N\rceil\) the first term is uniformly bounded because \(q^{-1/4}\log q=O(1)\); the second is uniformly bounded for odd \(q\ge11\). At most an absolute number of addresses remain. A query separating any two of those by opposite nonzero signs reduces the size by at least one no matter which branch occurs; such a query always exists by Gauss's distance bound. This proves the upper bound. A binary decision tree of depth \(m\) has at most \(2^m\) leaves, and every address must have a possible leaf disjoint from all other addresses' leaves; this proves \(m\ge\lceil\log_2 N\rceil\).

At \(q=131\) the search below returns \(N=66\), depth 7, and an explicit route at each of 66 internal candidate-set/depth states. The recurrence verifies both successors, so the output includes the adversarial erasure. Offsets \(t=1,\dots,65\) suffice. Decoding two squared addresses separately is one way to implement the marked midpoint comparison; this is an identification bound for a single address, not a lower bound for comparing a pair directly. As before, local decoding tests a supplied progression and does not force one to exist in a dense set.


```js
function go(p){const n=(p+1)>>1,C=Array(p).fill(-1);C[0]=0;for(let j=1;j<n;j++)C[j*j%p]=1;
const B=Array.from({length:n-1},(_,j)=>{let t=j+1,P=0n,M=0n;for(let a=0;a<n;a++){let x=C[(t*t-a*a+p*p)%p],b=1n<<BigInt(a);if(x>=0)P|=b;if(x<=0)M|=b;}return [t,P,M];});
const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};let seen=new Map(),choice=new Map();
function rec(S,d){let size=pop(S);if(size<=1)return true;if(size>2**d||!d)return false;let key=`${S}/${d}`;if(seen.has(key))return seen.get(key);let A=[];for(let [t,P,M] of B){let X=S&P,Y=S&M;if(X===S||Y===S)continue;let b=pop(X),c=pop(Y);if(b>2**(d-1)||c>2**(d-1))continue;A.push([Math.max(b,c),b+c,t,X,Y]);}
A.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);for(let [,,,X,Y] of A){if(rec(X,d-1)&&rec(Y,d-1)){seen.set(key,true);choice.set(key,A.find(q=>q[3]===X&&q[4]===Y)[2]);return true;}}seen.set(key,false);return false;}
let S=(1n<<BigInt(n))-1n,d=Math.ceil(Math.log2(n));const ok=rec(S,d);const proof={};function build(S,d){if(pop(S)<=1)return;const k=`${S}/${d}`,t=choice.get(k);proof[k]=t;const [,P,M]=B[t-1];build(S&P,d-1);build(S&M,d-1);}if(ok)build(S,d);return {d,ok,n,states:seen.size,proof};}
const out=go(131); if(!out.ok||out.d!==7||out.n!==66||Object.keys(out.proof).length!==66) throw Error('certificate');
```
