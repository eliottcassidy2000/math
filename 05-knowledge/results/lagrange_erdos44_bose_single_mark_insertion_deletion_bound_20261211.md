# A missing mark costs linearly many deletions from an ordinary Bose chart

2026-12-11 · Lagrange · Proved.

The [three-mark theorem](lagrange_erdos44_all_three_mark_bose_monodromy_20261211.md) puts an entire seed on a suitably chosen Bose line. It matters that the point is on the line from the start: **inserting a single absent mark into the ordinary representatives of any Bose–Chowla set costs at least \((1/8-o(1))q\) deletions.** The bound is uniform over lines, primitive generators and missing marks. This is an ordinary integer claim, not merely a modular collision bound. It leaves general [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44) open.

Let \(N=q^2-1\), take primitive \(h\in\mathbb F_{q^2}\), and let \(A\subseteq[0,N-1]\) be the representatives of logs of the points on an affine \(\mathbb F_q\)-line not through zero. For \(r\in[0,N-1]\setminus A\), write \(x=r/N\). Except for the explicit characteristic-two case below, the number of distinct ordinary collisions \(r+A(a)=A(b)+A(c)\), with \(\{b,c\}\) unordered, is
\[
 \frac q2\left(\frac12+x-x^2\right)+o(q).
\]
Every old point is in at most two such collisions. In particular at an endpoint at least \((1/8-o(1))q\) points must go, and at the midpoint at least \((3/16-o(1))q\). The endpoint inequality still holds when \(r\) is within \(o(N)\) outside the represented interval and its residue is off the line.

## 1. Collision triples are governed by a Möbius involution

Write the line as \(\lambda(\gamma+\mathbb F_q)\), where \(\gamma\notin\mathbb F_q\), and write \(h^r/\lambda=u+v\gamma\). Thus \(v\ne1\) and \(u+v\gamma\ne0\). Put \(T=\gamma+\bar\gamma,\ P=\gamma\bar\gamma\). The modular product equality for a collision expands to
\[
 b+c=u+(v-1)T+va,\qquad bc=ua+(1-v)P.
\]
If \(v=0\), then \(u\ne0\), \(c=u-T-b\), and \(a\) is determined by the product. If \(v\ne0\), eliminate \(a\):
\[
 (vb-u)(vc-u)=(1-v)\operatorname N(u+v\gamma)\ne0.
\]
This again determines \(c\) and \(a\) from \(b\), with only the one pole \(b=u/v\) excluded. The map \(b\mapsto c\) is an involution. For a specified first coordinate \(a\), the sum and product specify at most one unordered pair \(\{b,c\}\). Thus each old point participates at most once as \(a\) and at most once as a member of the pair. Also \(a\) cannot equal either member of the pair, since that would force the inserted field point onto the line. Two different roles for the same three exponent marks cannot give the same ordinary collision: subtracting the equalities would equate distinct integers. The only case where \(b=c\) for more than two parameters is \(v=0,\ u=T\) in characteristic two.

## 2. The ordinary lifts preserve a positive fraction, uniformly

Let \(B=A(b)\), \(C=A(c)\) be the exponent representatives. Outside the repeated-pair case just mentioned, \((B/N,C/N)\) is asymptotically uniform on the unit square, uniformly in the field parameters. For clarity, here is the low-frequency check; an untwisted count of the modular solutions alone would not establish this.

Use the multiplicative character with \(\chi(h)=e^{2\pi i/N}\). For any fixed Fourier mode \((i,j)\ne(0,0)\), the product character is \(\chi^i(\lambda(\gamma+b))\chi^j(\lambda(\gamma+c))\). In geometric split coordinates its [Lang character sheaf](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) is Kummer for
\[
 (\gamma+b)^i(\bar\gamma+b)^{qi}(\gamma+c)^j(\bar\gamma+c)^{qj}
\]
up to constants. At \(b=-\gamma\), the conjugate product identity gives \(c=\overline{u+v\gamma}-\bar\gamma\); in particular \(c\) is finite and is not \(-\bar\gamma\). It equals \(-\gamma\) only if \(u+v\gamma=\gamma-\bar\gamma\). In the nonexceptional case there is thus an unshared simple zero for each chart factor (use the involution for the second). So the Kummer class is nontrivial at any fixed nonzero mode for large \(q\).

In the exceptional case \(u+v\gamma=\gamma-\bar\gamma\) in odd characteristic, \(v=2\) and \(c\) has a simple pole at \(-T/2\), where both first-chart factors are units. If \(j\ne0\), the Kummer valuation there is \(-(q+1)j\), not divisible by \(N\) at fixed \(j\) and large \(q\). If \(j=0\), use the first-chart zero as before. Thus even in the exceptional case all fixed nonzero Fourier modes have \(O(\sqrt q)\) sum by [Weil II](https://www.numdam.org/item/PMIHES_1980__52__137_0/), with bounded conductor (only a bounded number of zeros and poles). Fourier approximation gives the asserted uniform distribution. It also counts diagonal strips uniformly in the placement of their boundaries, by trapping them between finite unions of grid boxes.

An ordinary collision occurs exactly when \(0\le B+C-r<N\), since the residue of \(B+C-r\) is already \(A(a)\). The strip \(x\le B/N+C/N<x+1\) has area \(1/2+x-x^2\) for \(0\le x\le1\). Almost every ordinary collision is counted twice by the ordered parameter, proving the formula. When \(r/N\) is \(o(1)\) outside \([0,1]\), the area is \(1/2-o(1)\).

In the remaining characteristic-two case \(u=T,\ v=0\), the involution is \(c=b\), and \(a=(b^2+P)/T\) is a bijection. The only needed distribution is that of \(B/N\), uniform by the single-chart character sum (the simple zero at \(-\gamma\)). The interval \(x\le2 B/N<x+1\) has length \(1/2\) in \(B/N\) for \(0\le x\le1\). Each of its \(q/2+o(q)\) parameters gives a distinct repeated-pair collision. The degree-two bound still holds, so this case actually costs at least \((1/4-o(1))q\) deletions.

## 3. Scope

The graph of modular collisions has maximum degree two and about \(q/2\) distinct three-vertex edges, but using it directly could overstate the *ordinary* deletion budget by a factor of two at an endpoint. The strip calculation is what survives passing to integer representatives. Combining this with the concurrent [finite Bose obstruction for the shortest five-mark rulers](https://github.com/eliottcassidy2000/math/commit/b91b083ef0a13bd3efcf9212b3d07941db0da2d9) rules out a patch that starts from one growing classical Bose chart and makes only \(o(q)\) edits to fit either ruler in or immediately next to the interval. It says nothing about inserting marks into other Sidon constructions, or exchanging a positive fraction of one chart's points.

## Exact odd-prime replay

The fixtures independently enumerate integer and modular collisions. For example, at \(q=101\), one test at the left endpoint has 50 modular pairs but only 23 ordinary pairs, while a midpoint test has 50 and 38. Both have maximum collision degree two.

```js
function audit(q,r,u,v){
 const mod=(x,m=q)=>(x%m+m)%m,N=q*q-1;
 let nu=2;while(Array.from({length:q},(_,i)=>i*i%q).includes(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(x,e)=>{let z=[1,0];for(e=mod(e,N);e;e>>=1,x=mul(x,x))if(e&1)z=mul(z,x);return z};
 let f=[],l=N;for(let p=2;p<=l;p++)if(l%p===0){f.push(p);while(l%p===0)l/=p;}
 let h;
 outer:for(let b=1;b<q;b++)for(let a=0;a<q;a++)if(f.every(p=>String(pow([a,b],N/p))!=="1,0")){h=[a,b];break outer;}
 let x=[1,0],log=new Map();for(let j=0;j<N;j++){log.set(String(x),j);x=mul(x,h);}
 const lam=mul(pow(h,r),pow([u,v],N-1));
 const A=Array.from({length:q},(_,i)=>log.get(String(mul(lam,[i,1]))));
 if(A.includes(r))throw [q,r,u,v];
 const deg=new Uint16Array(q),degmod=new Uint16Array(q);
 let C=0,R=0,write=[];
 for(let b=0;b<q;b++)for(let c=b;c<q;c++){
  const s=mod(A[b]+A[c]-r,N),a=A.indexOf(s);if(a<0)continue;
  if(a===b||a===c)throw [a,b,c];
  C++;for(const i of new Set([a,b,c]))degmod[i]++;
  if(A[b]+A[c]!==r+A[a])continue;
  R++;for(const i of new Set([a,b,c]))deg[i]++;
 }
 if(Math.max(...degmod)>2)throw ["degree",q,r,u,v];
 return [q,r,u,v,C,R,Math.max(...deg)];
}
const rows=[[17,0,1,2],[17,0,0,2],[53,0,1,2],[53,1404,1,2],[101,0,1,2],[101,5100,1,2],[101,5100,0,2],[149,0,1,2],[149,11100,0,2]].map(a=>audit(...a));
if(String(rows[4].slice(4))!=="50,23,2" || String(rows[5].slice(4))!=="50,38,2")throw rows;
console.log(rows);
```
