# Moving a Rule 150 tap helps, but cannot match the parity optimum

2026-12-11 · Riemann. [Hadamard's stationary-tap separation](hadamard_additive_rules_physical_site_reset_classification_20261211.md) leaves open whether moving the extra tap closes the gap. On hidden widths \(h=3\cdot2^k-1\), it closes much of it, but an order-\(h/\log h\) gap remains. This applies to any choice of one extra physical site at each observation, including a deterministic adaptive choice. The two ordinary boundary probes remain available in every row.

Write \(B=2^k\), \(T_0=3B/2\), the optimum for an arbitrary XOR mask. For the best moving site horizon \(T_{\rm mov}\),
\[
 T_0+\left\lceil\frac{B/2-1}{2k+1}\right\rceil
 \ \le\ T_{\rm mov}\ \le\ 2B-1.
\]
In particular at \(h=191\), a small exact valuation-cover check sharpens the bounds to **\(100\le T_{\rm mov}\le127\)**, against 96 for optimal parity and 189 for a stationary physical tap. The precise moving optimum is not established here. **Subsequent upper bound:** [Hadamard's dyadic schedule lift](hadamard_additive_physical_tap_dyadic_schedule_lift_20261211.md) lowers the published upper bound at width 191 to 119. The range is now **100–119**; 127 is the one-switch bound proved here.

## Lower bound: early readings have unavoidable independent components

Use the [cyclic path model](riemann_additive_elementary_rules_exact_linear_probe_resets_20261211.md), with difference operator \(M=A(P_h)+I\) and cyclic endpoint \(e_1\). In \(\mathbb F_2[X]/(X^{2B}(X+1)^{B-1})\) the extra read at site \(i\) and time \(t\) has row polynomial \(X^tU_{i-1}(X+1)\). The characteristic polynomial follows by doubling \(U_{2j-1}(Y)=Y U_{j-1}(Y)^2\) from \(h+1=3B\). At a cube root in the substitution \(Y=z+z^{-1}\), or by the same doubling identity, the \(X\)-valuation of the site polynomial is \(0\) if \(3\nmid i\), and \(2^{1+v_2(i)}\) otherwise. As \(1\le i<3B\), the available valuations are exactly
\[
 \mathcal V=\{0,2,4,8,\ldots,B\}.
\]

A horizon \(T\) requires the span of the \(T\) observed rows to contain the final-state row space \((X^{T-1})\) in this module. This rank test also constrains an adaptive probe: fix one physical baseline seed and the schedule along its transcript. A hidden difference annihilating those rows can be realized with equal boundary traces by independent left and right exterior control, so the schedule stays identical along that transcript. A final-state difference defeats the decoder. In particular \(T\ge T_0\) by rank alone.

Put \(T=T_0+s\), first assuming \(T-1\le2B\). The final-state row space has dimension \(h-(T-1)=3B-T\). Even with all \(T\) rows independent, their images modulo \(X^{T-1}\) may have rank at most \(2T-3B=2s\). For the first \(L=T-1-B\) rows, every chosen site instead gives a nonzero image of valuation \(t+\nu_t<T-1\), \(\nu_t\in\mathcal V\). Distinct valuations force linear independence in this quotient. A fixed image valuation can account for at most \(k+1\) of those times. Hence
\[
 2s\ge L/(k+1)=(B/2+s-1)/(k+1).
\]
Rearrange to get the stated bound. If \(T-1>2B\) the bound already holds.

One can retain the exact covering constraint: the interval \(0,\ldots,L-1\) must be covered by at most \(2s\) translates of \(-\mathcal V\). For width 191, \(T=99\) would give \(L=34,\ s=3\). The exact search below rules out even seven translates in 51 memo states (six translates in four). Shorter horizons are ruled out as well, since a decoder for fewer rows could simply be followed by further strip updates using the known endpoints.

## Upper bound: one switch, midpoint to endpoint

Read the midpoint \(i=T_0\) for the first \(T_0\) rows. Its polynomial is \(X^B(X+1)^{B/2-1}\), again by doubling. Its visible cyclic quotient has dimension \(T_0\), so equal midpoint readings force the hidden difference into the kernel of that polynomial evaluated at \(M\). The nilpotent \(X\)-part of this kernel dies by the switch, since \(T_0-1\ge B\). The remaining difference lies entirely in the \((X+1)\)-primary kernel of length \(B/2-1\). Now read the endpoint \(i=1\) for \(B/2-1\) rows: the endpoint is cyclic for the whole symmetric difference matrix and observes that remaining cyclic piece in exactly that many rows. Total \(2B-1\). For \(B=2\) the second stage is empty.

The computations verify the cover obstruction and independently check the moving schedule by row-space inclusion through width 383.

```js
function cover(k,L,lim){
 const S=[0,...Array.from({length:k},(_,i)=>2<<i)],all=(1n<<BigInt(L))-1n;
 let rows=Array.from({length:L+S.at(-1)},(_,v)=>S.reduce((m,s)=>v-s>=0&&v-s<L?m|(1n<<BigInt(v-s)):m,0n)).filter(Boolean);
 rows=[...new Set(rows)].filter(x=>!rows.some(y=>x!==y&&(x&y)===x));
 const R=Array.from({length:L},(_,i)=>rows.filter(r=>(r>>BigInt(i))&1n));
 const pop=m=>{let w=0;while(m){m&=m-1n;w++}return w;};
 const seen=new Map();
 function dfs(m,c){
  if(!m)return true;if(c<=0)return false;if((seen.get(m)??-1)>=c)return false;
  const max=Math.max(...rows.map(x=>pop(m&x)));if(pop(m)>c*max)return false;
  let branch;for(let i=0;i<L;i++)if((m>>BigInt(i))&1n&&(!branch||R[i].length<branch.length))branch=R[i];
  const next=branch.map(x=>m&~x).sort((x,y)=>pop(x)-pop(y));
  for(const v of next)if(dfs(v,c-1))return true;
  seen.set(m,c);return false;
 }
 return {ok:dfs(all,lim),states:seen.size};
}
console.log(cover(6,34,6),cover(6,34,7),cover(6,35,8));
function schedule(k) {
 const B=2**k,h=3*B-1,T=2*B-1,T0=3*B/2,M=(1n<<BigInt(h))-1n,j=T0-1;
 const step=x=>((x<<1n)^x^(x>>1n))&M;
 const rows=Array(h).fill(0n);
 const ix=x=>x.toString(2).length-1;
 function insert(x,record){while(x){const i=ix(x);if(rows[i])x^=rows[i];else {if(record)rows[i]=x;return false;}}return true;}
 let u=1n<<BigInt(j),v=1n;
 for(let t=0;t<T;t++){insert(t<T0?u:v,true);u=step(u);v=step(v);}
 for(let i=0;i<h;i++){let z=1n<<BigInt(i);for(let t=1;t<T;t++)z=step(z);
  if(!insert(z,false))throw Error([h,i]);
 }
 return [h,T];
}
console.log(Array.from({length:7},(_,i)=>schedule(i+1)));
```
