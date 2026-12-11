# Exact refreshed Hamilton gap from even order 36 and odd order 59

December 11, 2026. This bridges [Hadamard's threshold 176](hadamard_switch_refreshed_hamilton_exact_gap_from_176_20261211.md) down to **every even \(n\ge36\)** and **every odd \(n\ge59\)**. It keeps [Ramanujan's exact gap values and winning Walsh supports](tournament_dictionary_refreshed_hamilton_eventual_gap_20261211.md), with or without the converse merge. This concerns the weighted switch-refreshed ordered-word walk, not the literal Hamilton walk.

The gap remains \(8(n-2)/(n(n-1))\) at even order, with one mode \(K_{2,n-2}\), and \(16/n-64/(n)_2+64/(n)_3\) at odd order with two modes, supported on a four-cycle or \(K_{2,n-3}\) plus an isolate. The new range is certified by exact scalar inequalities, not enumeration of graphs or tournaments.

## Four-cycle counts tighten the sparse normal form

Let \(p\) be the odd-intersection probability of a support with a uniform Hamilton word. Let \(P\) be the conjectured winning probability (half the stated gap), and only consider \(p\le P\). Use the notation \(\delta,b,R\) of the earlier proof, with \(b=\lfloor n/4\rfloor\) and \(R=(n)_4/(n-4)_4\). The disjoint-block calculation, keeping the exact number of ordered distinct block pairs, gives
\[
 2p\ \ge\ \frac{b\delta}{1+(b-1)R\delta}.
\]
Thus \(\delta\le D:=2P/[b-2P(b-1)R]\) when the denominator is positive. Hadamard's anchored line-graph bound gives a normal form \(F=G\oplus\operatorname{cut}(S)\oplus\epsilon K_n\) with \(G\) of size \(m\), and
\[
 \frac{n-1}{n-3}\frac{m}{\binom{n-1}{2}}
 \left(1-\frac{m}{\binom{n-1}{2}}\right)\le D,\qquad
 m\le\frac12\binom{n-1}{2}.
\]

A four-cycle sees neither the cut nor the complete graph modulo two. Its number \(Y\) of \(G\)-edges therefore satisfies \(\delta=\Pr(Y\text{ odd})\). Each edge hits with probability \(8/(n)_2\). Each pair of adjacent edges hits with probability \(8/(n)_3\), by counting the four adjacent pairs per cycle; a disjoint edge pair hits with probability \(16/(n)_4\), counting the two disjoint pairs per cycle. For \(n\ge5\) both probabilities are at most \(8/(n)_3\). The elementary pointwise inequality \(\mathbf1_{Y\ \mathrm{odd}}\ge Y-Y(Y-1)\) now gives
\[
 \delta\ge\frac{8m}{(n)_2}-\frac{8m(m-1)}{(n)_3}.
\]
Combining with \(D\) shrinks the defect budget substantially (at odd order 59 it goes from at most 43 edges to at most 14). This is a feedback test: the same local frequency that found a sparse representative is reread *on* that representative.

## Endpoint incidences remove the residual cases

The normalization and stabilizer tests of the earlier proofs apply as soon as the indicated number of untouched vertices exists. For odd \(n\) take \(S=\operatorname{odd}(G)\). Two untouched vertices rule out \(\epsilon=1\) by their negative stabilizer transposition, and an isolated-edge component of \(G\) is forbidden for the same reason. Thus \(s=|S|\le4m/3\). Write \(A\) for the number of adjacent pairs of \(G\)-edges and \(L=\sum_{v\in S}\deg_G(v)\). Then \(A\ge\lceil m/2\rceil\): the number of nonisolated vertices is at most \(m+\lfloor m/2\rfloor\), and at each nonisolated vertex \(\binom{\deg}{2}\ge \deg-1\). Also \(L\ge s\). For even \(n\) one untouched vertex suffices for Eulerianity of \(G\). Rule out \(\epsilon=1\) using \(1-n/[2(n-1)]-2m/n>P\). Then \(s\) is even, \(s\le n/2\), and the endpoint cut bound gives \(2s(n-s)/(n)_2\le P+2m/n\).

Put \(u=m+s\). The event count for path oddness sums all \(G\)-edge occurrences and the two endpoints-in-\(S\) indicators. Its mean is \(2u/n\). Its second factorial moment is exactly
\[
 \frac{4u(u-1)-2s(s-1)-4A-4L}{(n)_2}.
\]
Adjacent path edges cost \(2/(n)_2\) instead of \(4/(n)_2\). At either word endpoint, a specified \(G\)-edge hits jointly with that endpoint lying in \(S\) with probability \((2s-|S\cap e|)/(n)_2\). The two endpoint indicators have joint probability \(s(s-1)/(n)_2\). These are precisely the corrections above. Subtract this factorial moment from the mean to obtain a lower bound for \(p\), using \(A,L\ge0\) at even order and their sharper bounds at odd order.

The following integer checks exclude every \(u\ge3\) at even orders 36 through 174 and every \(u\ge5\) at odd orders 59 through 175, after the necessary tests just proved. At \(n\ge176\) use Hadamard's analytic threshold. The surviving cases and their exact multiplicities are Ramanujan's small-\(u\) classification, which is valid in all the orders considered here.

## Exact certificate (129 orders)

```js
function cert(n) {
 const odd=Boolean(n%2n), d2=n*(n-1n),d3=d2*(n-2n),d4=d3*(n-3n);
 const P=odd?8n*(n-1n)*(n-2n)-32n*(n-2n)+32n:4n*(n-2n)**2n;
 const den=d3, b=n/4n, Rden=(n-4n)*(n-5n)*(n-6n)*(n-7n);
 const dt=2n*P*Rden, db=b*den*Rden-2n*P*(b-1n)*d4;
 if(db<=0n)throw Error("delta denominator");
 const N=n-1n, C=N*(N-1n)/2n;
 let m=0n;
 for(let k=1n;k<=C/2n;k++){
   if(db*N*k*(C-k)>dt*(N-2n)*C*C)break;
   if(db*(8n*k*(n-2n)-8n*k*(k-1n))<=dt*d3)m=k;
 }
 if(odd&&n-2n*m<2n)throw ["isolates",n,m];
 if(!odd&&(n-2n*m<1n || den*(2n*d2-n*n-4n*m*(n-1n))<=2n*d2*P))throw ["complete",n,m];
 for(let k=0n;k<=m;k++)for(let s=0n;s<=(odd?4n*k/3n:n/2n);s+=2n) {
    if(!odd&&(k===1n||k===2n||den*(2n*s*(n-s)-2n*k*(n-1n))>P*d2))continue;
    const u=k+s;
    if(u<(odd?5n:3n))continue;
    const two=4n*u*(u-1n)-2n*s*(s-1n)-(odd?4n*s+4n*((k+1n)/2n):0n);
    if(den*(2n*u*(n-1n)-two)<=P*d2)throw ["second moment",n,k,s];
 }
 return m;
}
let checked=0;
for(let n=36n;n<176n;n++)if(n%2n===0n||n>=59n){cert(n);checked++;}
console.log("orders checked:", checked);
```
