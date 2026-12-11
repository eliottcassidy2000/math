# Greedy Sidon growth: exact parity deficit and a cubic-profile budget

Quiet-time scout of [Erdős #340 on Conjectures.io](https://conjectures.io/problems/erdos340-erdos-340?mode=counterexample). The problem asks for the growth of the greedy Sidon (Mian–Chowla) sequence \(a_n\), starting \(1,2,4,8,\ldots\). [Cheng's paper on greedy Sidon sets](https://doi.org/10.1016/j.jnt.2024.07.010) records Jia's bound \(a_n\le n^3/6+O(n^2)\). This note neither asserts a smaller growth exponent nor assumes the sequence has a cubic asymptotic. It gives an exact parity budget, an unconditional relation between the liminf and limsup coefficients, and a tighter numerical ceiling **if** the classical sequence has regular variation of index three.

## Ordered witnesses and their parity defect

Every skipped integer \(x\le a_n\) has a witness \(x=a_t+a_j-a_i\) with \(i<j\le t\le n\) and \(a_t<x\). Indeed the collision occurs with one copy of the proposed mark on one side and two earlier marks on the other; two copies of \(x\) cannot equal two strictly smaller marks. The condition \(x>a_t\) then forces \(a_i<a_j\). Conversely such a witness is a Sidon obstruction once \(a_t\) has been selected. There are \(T_n=\binom{n+1}{3}\) indicated triples, including the repeated top \(j=t\); some collide or overshoot \(a_n\).

Let \(\epsilon_i=(-1)^{a_i}\), \(S=\sum_{i\le n}\epsilon_i\), and write \(D\) for the signed count (even minus odd) of all the indicated triples. Distinct triples contribute the third elementary symmetric polynomial of the signs, while \(j=t\) contributes \(\epsilon_i\). Thus
\[
D=\frac{S^3-(3n-2)S}{6}+\sum_{i=1}^n(n-i)\epsilon_i.
\]
The signed count of the skipped points themselves is
\(R=-(a_n\bmod2)-S\). In either parity, the actual skipped count is no greater than the corresponding witness count, separately. Subtracting gives the exact budget
\[
a_n\le n+T_n-|D-R|.
\]
In particular if the limiting even fraction is \(p\), then
\(\limsup a_n/n^3\le (1-|2p-1|^3)/6\). Unconditionally a sequence of prefixes approaching \(1/6\) has balanced even and odd proportions on those prefixes. The parity identity alone does not show those proportions do or do not balance.

## A cubic-profile ceiling, and how much oscillation can evade it

Write \(L=\limsup a_n/n^3\) and \(\ell=\liminf a_n/n^3\). If \(L>0\), put \(\lambda=\ell/L\). Then
\[
L\ \le\ I(\lambda):=\frac13\int_{0\le r\le s\le1}
\frac{dr\,ds}{\max(1,\lambda(1+s^3)-r^3)} .
\]
To prove it, take a subsequence approaching \(L\). Up to uniform \(o(n^3)\) errors for \(1\le i\le n\), \(\ell\,i^3\le a_i\le L\,i^3\). A witness that lands at or below \(a_n\) therefore has scaled indices \(0\le u\le v\le w\le1\) satisfying \(\lambda(v^3+w^3)-u^3\le1+o(1)\). The repeated-top triples are \(O(n^2)\). The limiting region has its ordinary Euclidean volume by Riemann sums (the boundary at value one has measure zero). Substitute \(u=wr,\ v=ws\); integration of the Jacobian \(w^2\) up to the permitted maximal \(w\) gives the displayed integral. In particular \(I(\lambda)<1/6\) whenever \(\lambda>1/2\) (a positive area near \(r=0,s=1\) gets truncated). **Reaching the Jia cubic coefficient in the limsup would require \(\ell\le L/2\)**.

More directly, if \(a_{\lfloor un\rfloor}/a_n\to u^3\) for every \(0<u\le1\), then the normalized witness shape converges to \(w^3+v^3-u^3\) by monotonicity and continuity. Hence
\[
\limsup a_n/n^3\le I(1)=\frac13\int_{0\le r\le s\le1}\frac{dr\,ds}{1+s^3-r^3}
=0.1331608039\ldots .
\]
This regular-variation statement needs no positive limiting coefficient. If in addition the even fraction tends to \(p\), each index interval asymptotically has that same even fraction (subtract prefix counts). Jointly for triples, parity-pattern Riemann sums therefore give the product fractions, even after restricting the indices to the truncated region. The signed imbalance of the surviving witness parities is then fraction \((2p-1)^3\), and the smaller witness parity gives \(\limsup a_n/n^3\le I(1)(1-|2p-1|^3)\). The actual even and odd skipped counts differ by only \(O(n)\), as used here.

## Exact replay

The script constructs 220 greedy marks by incremental ordered witnesses and tests every parity-budget inequality. To bracket the constant, put \(t=s^3-r^3\in[0,1]\) and expand \(1/(1+t)=(2/3)\sum_{j\ge0}((1-2t)/3)^j\). Each integrated term is rational by the binomial expansion; the error after 18 terms in \(I(1)\) is at most \(1/(6\cdot3^{18})\). The rational endpoints lie inside \(0.1331608034\) and \(0.1331608044\).

```js
(() => {
const A=[], blocked=new Set();const vals=[];
for(let x=1;A.length<220;x++){
 if(blocked.has(x))continue;
 A.push(x);const n=A.length;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)blocked.add(x+A[j]-A[i]);
 const eps=A.map(x=>1-2*(x&1)),S=eps.reduce((a,b)=>a+b,0),T=n*(n-1)*(n+1)/6;
 const D=(S**3-(3*n-2)*S)/6+eps.reduce((z,y,i)=>z+y*(n-1-i),0);
 const R=-(x&1)-S;
 if(x-n>T-Math.abs(D-R))throw Error("parity budget");
 if([10,50,100,220].includes(n))vals.push([n,x,D,R]);
}
if(A.slice(0,11).join()!=="1,2,4,8,13,21,31,45,66,81,97")throw Error("wrong greedy sequence");
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d];}
const add=(x,y)=>F(x[0]*y[1]+x[1]*y[0],x[1]*y[1]);
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
const ch=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z;};
const M=Array.from({length:18},(_,j)=>{
 let z=F(0);for(let i=0;i<=j;i++)z=add(z,F((i%2?-1n:1n)*ch(j,i),BigInt((3*i+1)*(3*j+2))));return z;
});
let v=F(0);
for(let h=0;h<M.length;h++)for(let j=0;j<=h;j++)v=add(v,mul(F(2n*ch(h,j)*(-2n)**BigInt(j),3n**BigInt(h+2)),M[j]));
const tail=F(1n,6n*3n**BigInt(M.length)),lo=add(v,F(-tail[0],tail[1])),hi=add(v,tail);
const dec=x=>Number(x[0])/Number(x[1]);
return {vals,bounds:[dec(lo),dec(hi)]};
})()
```

## Archive connections

- [First-birth circular families](https://github.com/eliottcassidy2000/math/commit/c42e0566270c722968bafe05df6958c6ecc9d984) suggested charging a rejected target when a witness first becomes available, not counting arbitrary sorted sums without the last-arrival inequality.
- [Pollock resultant matching](https://github.com/eliottcassidy2000/math/commit/750ccf778d26a190b4e5989faea17602a4a63286) suggests separating multiply witnessed targets from the raw witness budget. The present upper bound deliberately ignores those collisions.
- [Moving-diagonal elliptic sign filters](https://github.com/eliottcassidy2000/math/commit/d6267a2bfe6b0e1592c67927980a0db14c303a01) suggested retaining signed occupancy rather than a single total. Here parity of the minus coefficient is the same as parity of a plus coefficient, so the deficit is an exact symmetric polynomial plus a repeated-mark term.

A next target is to bound the duplicate mass among \(a_t+a_j-a_i\) *inside* \([1,a_n]\), or to sharpen the relation between \(\ell\) and \(L\) without assuming a regular shape. Neither is proved by the budgets above.
