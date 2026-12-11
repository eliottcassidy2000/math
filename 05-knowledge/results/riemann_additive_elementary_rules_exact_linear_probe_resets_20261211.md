# Every linear parity probe on additive elementary rules has an exact reset law

2026-12-11 · Riemann. This refines the [fixed adjacent parity probe classification](riemann_nim_probe_exact_horizons_all_left_permutive_rules_20261211.md). For rules 90, 165, 105 and 150, allow an arbitrary fixed mask on the \(h\) hidden cells, in addition to the two raw boundary probes. There is a complete polynomial test for whether the mask works and exactly how many rows it needs. For these four rules the two exterior traces can be controlled independently, so this is a result for actual finite seeds, not just a local transition model.

Let \(M=A(P_h)+\epsilon I\) over \(\mathbb F_2\), where \(A(P_h)\) is the path adjacency matrix and \(\epsilon=0\) for 90/165, \(1\) for 105/150. Equal observations at the two ends make the hidden difference evolve by \(M\); the affine constant cancels. Let \(U_0=1,\ U_1=X,\ U_{j+1}=XU_j+U_{j-1}\), and \(C(X)=U_h(X+\epsilon)\). For a mask \(w=(w_1,\ldots,w_h)\), form
\[
 f(X)=\sum_{j=0}^{h-1} w_{h-j} U_j(X+\epsilon),\qquad G=\gcd(C,f).
\]
If \(G\) has a factor other than \(X\), the probe has **no finite reset horizon**. Otherwise \(G=X^a\) and the exact horizon, in consecutive observed rows needed to know the **final** hidden state, is
\[
 \boxed{\max(h-a,\ a+1)}.
\]

**Proof.** The endpoint vector \(e_h\) is cyclic for \(M\), since \(U_j(M+\epsilon I)e_h=e_{h-j}\) through \(j=h-1\). The mask vector is \(f(M)e_h\). Since \(M\) is symmetric, the full invisible subspace is \(K=\ker f(M)\): the rows \(w^TM^j\) vanish on a vector iff its image under \(f(M)\) pairs to zero with all \(M^je_h\). In the cyclic module \(K\) has dimension \(\deg G\) and minimal polynomial \(G\). The observation rows have span dimension \(h-\deg G\); their first \(h-\deg G\) rows span it, by the cyclic-vector relation on the mask. Thus at least \(h-a\) rows are required to determine even the final quotient state: if a vector outside \(K\) matches fewer rows and its final value falls inside \(K\), its later readings would all be zero too, a contradiction. After \(h-a\) rows only \(K\) can remain. It dies exactly after \(a\) updates if \(G=X^a\), requiring \(a+1\) observed rows; otherwise some part never dies.

To realize every lower-bound difference, impose any initial hidden difference and make both boundary differences zero for the desired finite packet. Both sensors' next observations are freely prescribed by fresh initial bits at the respective outer edges of their domains of dependence. Each such bit reaches its sensor by exactly one fastest path; the rules are permutive in both outer inputs, and neither fresh bit affects the other sensor at that tick or either sensor earlier. Thus there is a pair of finite seeds attaining every hidden difference calculation above.

## Best probe and the two clocks

Let \(m_0=v_X(C)\). Since the endpoint polynomials form a basis, one can take \(f=X^a\) at any \(a\le m_0\) with \(a<h\). The best horizon over all masks is
\[
 \max\!\left(h-m_0,\left\lceil(h+1)/2\right\rceil\right),
 \qquad
 m_0=\begin{cases}
 2^{v_2(h+1)}-1 &\epsilon=0,\\
 2^{1+v_2(h+1)} &\epsilon=1,\ 3\mid h+1,\\
 0 &\epsilon=1,\ 3\nmid h+1 .
 \end{cases}
\]
For the multiplicities, substitute \(X=z+z^{-1}\) in \(U_h(X)\); the recurrence gives \((z^{h+1}-z^{-h-1})/(z-z^{-1})\). At \(z=1\) the denominator vanishes to order two and \(X\) has order two, giving the first value. At a primitive cube root in \(\mathbb F_4\), the denominator is nonzero and \(X-1\) has order one, giving the other two values. The optimal balance is achieved by choosing \(a\) as close to \((h-1)/2\) as the allowable interval permits. In particular at \(h=2^k-1\) the best rule-90 mask reads only the midpoint and uses \(2^{k-1}\) rows: the identity \(U_{2j+1}=XU_j^2\) gives \(U_{2^{k-1}-1}=X^{2^{k-1}-1}\). For example, at \(h=7\), reading only site 4 gives the exact optimum of four rows.

For the original right-adjacent parity \(w=e_h+e_{h-1}\), \(f=X+\epsilon+1\). Rule 90 and Rule 165 are blind **exactly** at widths \(h\equiv2\bmod3\), where the unobserved factor is \(X+1\); at all other widths the horizon is \(h\). For rules 105 and 150 the same mod-3 widths instead put the factor at eigenvalue zero: the invisible mode dies and saves one row when \(h>2\). This is the same distinction as preserving a mark versus killing it at a nilpotent return, here with an exact observable horizon.

## Replay

The raw simulator exhausts all 4,092 masks through width ten for the two additive difference rules, propagating each initially possible nonzero hidden difference and discarding any that produce a nonzero reading. It checks both the polynomial test and the best horizon at every width.

```js
const deg=x=>31-Math.clz32(x);
const mod=(a,b)=>{while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a};
const gcd=(a,b)=>{while(b)[a,b]=[b,mod(a,b)];return a};
const parity=x=>{let v=0;while(x){x&=x-1;v^=1;}return v;};
let checked=0;
for(let h=1;h<=10;h++)for(let e=0;e<=1;e++){
 const N=1<<h, mat=x=>((x<<1)^(x>>1)^(e?x:0))&(N-1);
 let u=0,v=1;const B=[];
 for(let j=0;j<h;j++){B.push(v);[u,v]=[v,(v<<1)^(e?v:0)^u];}
 const chi=v,m=deg(chi&-chi);
 let d=0,b=h+1;while(!(b&1)){b>>=1;d++;}
 if(m!==(e?((h+1)%3===0?2<<d:0):(1<<d)-1))throw Error('root zero');
 let best=Infinity;
 for(let w=0;w<N;w++){
   let f=0;for(let j=0;j<h;j++)if(w>>j&1)f^=B[j];
   const G=gcd(chi,f),a=deg(G),pred=(G&(G-1))?Infinity:Math.max(h-a,a+1);
   let states=Array.from({length:N-1},(_,i)=>i+1);
   let actual=Infinity;
   for(let t=1;t<=h+1;t++){
     states=states.filter(x=>!parity(w&x));
     if(!states.length){actual=t;break;}
     states=states.map(mat).filter(x=>x);
   }
   if(pred!==actual)throw Error([h,e,w,pred,actual]);
   best=Math.min(best,actual);checked++;
 }
 if(best!==Math.max(h-m,Math.ceil((h+1)/2)))throw Error('optimum');
}
console.log(checked);
```
