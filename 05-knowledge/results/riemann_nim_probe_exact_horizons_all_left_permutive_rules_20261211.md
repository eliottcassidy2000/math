# Exact parity-probe horizons for all left-permutive elementary rules

2026-12-11 · Riemann. The [Rule 30 width theorem](rule30_suffix_nim_read_sharp_hidden_strip_reset_20261211.md) extends to a complete classification of the sixteen rules of the form \(f(L,C,R)=L\oplus g(C,R)\). The probes are \(A=X_0,\ B=X_{h+1},\ P=X_{h-1}\oplus X_h\) at each tick. The horizon is the fewest observed consecutive rows that always determine the final hidden strip, over finite seeds.

| Wolfram rules | Exact horizon for \(h\ge3\) |
|---|---|
| 15, 60, 195, 240 | \(h-1\) |
| 105, 150 | \(h-1\) if \(h\equiv2\bmod3\), otherwise \(h\) |
| 30, 120, 135, 225 | \(h\) |
| 45, 75, 90, 165, 180, 210 | Not universal in width: already no bounded horizon at \(h=2\) |

At \(h=2\), the ten rules in the first three rows all have horizon two. The last row makes no assertion at other specific widths.

## Decoder and its two speedups

Let \(Y=X_h,\ Z=X_{h-1}\). At a fixed \(B_t=b\),
\[
Y_{t+1}=P_t\oplus Y_t\oplus g(Y_t,b),\qquad
B_{t+1}=Y_t\oplus g(b,X_{h+2,t}).
\]
One can always read \(Y_{t+1}\) from \(P_t,B_t,B_{t+1}\) iff for each bit \(b\), either the column \(g(\cdot,b)\) is nonconstant or the row \(g(b,\cdot)\) is constant. In the first case \(Y_t\oplus g(Y_t,b)\) is constant, and in the second the right-probe update reveals \(Y_t\). If both conditions fail, the missing right exterior can compensate either \(Y_t\), giving the same observables but different \(Y_{t+1}\). Evaluating the sixteen truth tables gives the ten successful rules. As \(Z=Y\oplus P\), the adjacent inversion \(X_{j-1,t}=X_{j,t+1}\oplus g(X_{j,t},X_{j+1,t})\) now reads the strip at time 1 from \(h\) observed rows; advance with the known boundary traces. With \(h\ge3\) and \(g\) independent of its right argument, \(B_1\) already reveals \(Y_0\), and the first equation then rolls out the entire \(Y\)-trace. Inverting from time 0 saves one row.

For rules 105 and 150, consider two seeds with equal readings for \(h-1\) rows. Adjacent inversion from time 1 shows agreement at sites \(2,\ldots,h\) in row 1. Their difference \(\delta\) evolves by \(\delta'_j=\delta_{j-1}\oplus\delta_j\oplus\delta_{j+1}\), irrespective of the additive constant. In row 0, the endpoint data give \((\delta_{h-1},\delta_h,\delta_{h+1})=(a,a,0)\) and \(\delta_0=0\). The agreement in row 1 forces the triple pattern to repeat backward down to site 1: successive triples are \(aa0,\ 0aa,\ a0a\). Thus \(\delta_1+\delta_2=0\) iff \(a=0\) or \(h\equiv2\bmod3\). At the latter widths site 1 in row 1 also agrees, permitting the one-row speedup.

## Physical lower bounds

All left-permutive rules have the lower bound \(h-1\) for \(h\ge3\). Start with a difference only at site 1 to the right of \(A\), and prescribe a shared \(A\)-trace by choosing the fresh initial bit at site \(-t\) in each seed independently. Left permutivity controls the reading via its unique fastest path. The rightmost difference advances one site per step until the parity sees it, so the seeds agree on all three probes for \(h-2\) rows and differ on their final strip. With \(h=2\), one row records only the parity of two hidden bits and is insufficient.

For the sharp \(h\) bound it is enough to arrange row-0 agreement of the probes and a row-1 difference exactly at site 1 in the needed cone. The same left-trace control and propagation then hide the difference for a total of \(h-1\) rows.

* For the two three-input affine rules at \(h\not\equiv2\bmod3\), start with the nonzero difference pattern from the argument above, with \(a=1,\delta_0=0\), and continue the period-three pattern to the right far enough. Row 1 has only the indicated difference in the cone.
* For rules 30 and 225, take hidden words \(0^h,1^h\) with both probe bits zero. At \(h+2\) use \(0,1\) respectively and farther right use \(1,0\) respectively, up to a safe truncation. For 30, \(g(C,R)=C\lor R\); for 225, \(g(C,R)=\neg(C\lor R)\). In either case direct substitution shows row-1 agreement from site 2 through the right seam and onward, with a difference at site 1. Rules 120 and 135 follow by conjugating with symbol complement. For finite-seed witnesses under that conjugacy, complement only on a sufficiently long interval, then truncate outside the observation cone.

## Six nonresets realized on actual tapes

The table gives paired periodic spatial tapes starting at site 2, which is \(Y\) for width two. Each entry is a temporal column encoded least-significant bit first, with time period \(t\). Prepend columns by the unique backward recurrence \(C_{j-1}=\operatorname{ror}_t(C_j)\oplus g(C_j,C_{j+1})\), where \(g\) acts bitwise. Each listed tape satisfies the recurrence cyclically. Two backward steps from the start give the same \(A\) on the two tapes; \(B\) and \(P\) also agree, but the \(Y\)-columns differ at every tick.

| Rule | \(t\) | First tape | Second tape |
|---|---:|---|---|
| 210 | 2 | 1,0,1,2,0,2 | 2,0,2,1,0,1 |
| 180 | 2 | 1,3,1,2,3,2 | 2,3,2,1,3,1 |
| 165 | 1 | 0,0,1 | 1,0,0 |
| 90 | 1 | 0 | 1,0,1 |
| 75 | 1 | 0,1,1 | 1,1,0 |
| 45 | 1 | 0,0,1 | 1,0,0 |

Truncate the physical tapes outside the appropriate light cone to get arbitrarily long actual finite-seed examples. This uses the same backward-column test as the two-probe blind-gap work, but with the parity constraint enforced. There are two different roles for the short clocks: period-three differences control the sharp extra row in an additive rule, whereas time-periodic paired tapes prove the absence of a reset in six other rules.

## Replay

```js
const good=[0,1,3,6,7,8,9,12,14,15];
const bad=[
 [2,2,0,3,[1,0,1,2,0,2],[2,0,2,1,0,1]],
 [4,2,3,3,[1,3,1,2,3,2],[2,3,2,1,3,1]],
 [5,1,0,1,[0,0,1],[1,0,0]],
 [10,1,0,0,[0],[1,0,1]],
 [11,1,1,1,[0,1,1],[1,1,0]],
 [13,1,0,1,[0,0,1],[1,0,0]]
];
const g=(n,c,r)=>n>>(2*c+r)&1;
const test=(x,msg)=>{if(!x)throw Error(msg)};
for(let n=0;n<16;n++) {
 let A=Array.from({length:8},(_,i)=>new Set);
 for(let z=0;z<2;z++)for(let y=0;y<2;y++)
 for(let b=0;b<2;b++)for(let r=0;r<2;r++)
  A[(z^y)*4+b*2+(y^g(n,b,r))].add(z^g(n,y,b));
 test(A.every(s=>s.size<=1)===good.includes(n),'one-step test');
}
for(const [n,t,A,P,U,V] of bad) {
 const sh=x=>(x>>1)|((x&1)<<(t-1));
 function back(c,r){let x=sh(c);for(let j=0;j<t;j++)
   x^=g(n,(c>>j)&1,(r>>j)&1)<<j;return x;}
 for(const w of [U,V]) {
  for(let i=0;i<w.length;i++)test(w[i]===back(w[(i+1)%w.length],w[(i+2)%w.length]),'periodic tail');
  const z=back(w[0],w[1]);
  test(back(z,w[0])===A&&(z^w[0])===P,'left probes');
 }
 test(U[1%U.length]===V[1%V.length]&&(U[0]^V[0])===(1<<t)-1,'right probes');
}
function lower(n,h){
 const nonlinear=[1,14].includes(n), long=nonlinear||([6,9].includes(n)&&h%3!==2);
 const T=long?h-1:h-2, L=h+5,N=5*h+20;
 const x=new Uint8Array(N),y=new Uint8Array(N), I=j=>L+j;
 if(nonlinear){
   for(let j=1;j<=h;j++)y[I(j)]=1;
   y[I(h+2)]=1;
   for(let j=h+3;I(j)<N;j++)x[I(j)]=1;
 } else if(long){
   y[I(h-1)]=y[I(h)]=1;
   for(let j=h-1;j>=2;j--)y[I(j-1)]=y[I(j)]^y[I(j+1)];
   for(let j=h+1;I(j+1)<N;j++)y[I(j+1)]=y[I(j-1)]^y[I(j)];
 } else y[I(1)]=1;
 const step=b=>b.map((c,i)=>(b[i-1]??0)^g(n,c,b[i+1]??0));
 const tick=(b,t)=>{while(t--)b=step(b);return b;};
 for(const b of [x,y])for(let t=1;t<T;t++)b[I(-t)]^=tick(b,t)[I(0)];
 let a=x,b=y;
 for(let t=0;t<T;t++){
   const V=v=>[v[I(0)],v[I(h+1)],v[I(h-1)]^v[I(h)]].join('');
   test(V(a)===V(b), 'equal probes '+[n,h,t]);
   if(t===T-1)test(a.slice(I(1),I(h+1)).some((v,j)=>v!==b[I(j+1)]),'hidden disagreement');
   a=step(a);b=step(b);
 }
}
for(const n of [0,1,3,6,9,12,14,15])for(let h=3;h<=64;h++)lower(n,h);
console.log('16 truth tables, six physical periodic obstructions, and 496 finite lower witnesses verified');
```
