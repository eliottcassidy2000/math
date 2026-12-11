# Sharp Carmichael tower drift survives two repeated odd labels

December 11, 2026. The three sharp [Fermat-carrier drift bounds](riemann_carmichael_joint_fermat_carrier_dyadic_drift_20261211.md) hold on the larger domain
\[
             v_3(D),v_5(D)\le2,\qquad v_{17}(D)\le1 .
\]
For \(m=2^kD\), \(A(m)=|\varphi^{-1}(m)|\) and \(h\ge0\), the sharp factors in \(A(2^hm)\ge \lceil cA(m)\rceil\) are still \(8/9,16/17,32/33\), according as \(257\mid D\); \(257\nmid D,\ 65537\mid D\); or both higher Fermats are absent. The same examples \(D=257,65537,1\) attain the constants.

There is also a second region: if \(v_3(D),v_5(D),v_{17}(D)\le2\) and \(137\nmid D\), the uniform \(8/9\) factor still holds and is sharp across that region. No higher-bit improvement is claimed in the second region.

## Replace the set partition by a residual-capacity chart

The old set partition is no longer valid when labels can be spent twice. Instead use the following nine explicit prime carriers:
\[
\begin{array}{c|rrrrrrrrr}
p&7&11&31&137&103&1361&1021&13&41\\\hline
\text{odd part of }p-1&3&5&15&17&51&85&255&3&5\\
v_2(p-1)&1&1&1&3&1&4&2&2&3
\end{array}
\]
The two new donors are particularly cheap: \(13-1=4\cdot3\), \(41-1=8\cdot5\).

Normalize a literal odd preimage as follows. Remove **all powers** of \(3,5,17\); remove the first powers of \(257,65537\) when their exponent is exactly one; remove a listed carrier only when its exponent is exactly one. The remaining base is \(B\). Let \(P\) be the set of carriers pinned in \(B\), which have exponent at least two. The unspent row budget \(r=(r_3,r_5,r_{17})\) is determined by dividing \(D\) by the odd part of \(\varphi(B)\) and taking the three valuations. Bases whose quotient contains another prime need not be considered, since no removed label can supply it.

For a subset \(Q\) of the unpinned carriers, write \(d(Q)\) for the total three-dimensional odd debit and \(g(Q)\) for its grade. It is admissible if \(d(Q)\le r\) coordinatewise. At a row \(f\) with \(d_f(Q)<r_f\), the restored exponent of \(f\) is forced to be \(1+r_f-d_f(Q)\). Its grade cost is just \(v_2(f-1)\), independently of this positive exponent. Where \(d_f(Q)=r_f\), one may omit \(f\) or insert it once. Thus the contribution from \(Q\), before optional higher Fermats, is exactly
\[
         z^{g(Q)}
          \prod_{f:\ d_f(Q)<r_f}z^{v_2(f-1)}
          \prod_{f:\ d_f(Q)=r_f}(1+z^{v_2(f-1)}).
\]
Every indicated integer normalizes back to \(B\); different choices give different odd integers. In particular this counts interacting choices despite repeated debits, and does not require that powers of 3 or 5 can be replaced by a single uniformly cheaper carrier. Multiplying by the optional higher-grade bits and converting the odd polynomial to partial sums plus its current coefficient gives the literal \(A\) contribution.

With a coordinate cap vector \(c\), necessarily \(d(P)+r\le c\): even pinned powers debit their predecessor's three odd labels at least once. The certificate below tests every such pair \((P,r)\), including some that may never be realized. If \(137\nmid D\) then \(137\) is not pinned, since \(137^2\) would spend 137 in the odd part. We only use this restriction on the pinned set, not an assumption that 137 is absent from all possible preimages.

## Finite certificate and its boundary

There are 329 admissible pin-and-residual profiles for \(c=(2,2,1)\). Over all those profiles, the minimum forward ratios for higher optional bits \(\varnothing,\{8\},\{16\},\{8,16\}\) are \(8/9,16/17,8/9,32/33\). For \(c=(2,2,2)\) with 137 forbidden among the pinned carriers there are 443 profiles, and all four minima are \(8/9\). This intentionally compares **arbitrary** shifts, not products of one-step bounds. Summing the groupwise bounds and taking an integer ceiling proves the assertions. The examples attaining the first result already satisfy the second region's \(137\nmid D\) constraint when its minimum \(8/9\) is needed.

~~~js
const blocks=[1,2,3,4,5,6,7,1,2], costs=[1,1,1,3,1,4,2,2,3];
const arr=Array.from({length:512},(_,s)=>{
 const d=[0,0,0];let g=0;
 for(let j=0;j<9;j++)if(s>>j&1){
   g+=costs[j];for(let i=0;i<3;i++)d[i]+=blocks[j]>>i&1;
 }
 return {s,d,g};
});
function check(cap,ban){
 const all=arr.filter(q=>q.d.every((x,i)=>x<=cap[i]));
 let minima=Array.from({length:4},()=>[1,1]), profiles=0;
 for(const P of all)if(!(P.s&ban)){
  for(let a=0;a<=cap[0]-P.d[0];a++)
  for(let b=0;b<=cap[1]-P.d[1];b++)
  for(let c=0;c<=cap[2]-P.d[2];c++){
   profiles++;const r=[a,b,c];
   for(let H=0;H<4;H++){
    const f=Array(48).fill(0);
    for(const Q of all)if(!(P.s&Q.s)&&Q.d.every((x,i)=>x<=r[i])){
     let g=Q.g, shift=[0];
     for(let i=0;i<3;i++)if(Q.d[i]<r[i])g+=1<<i;
       else shift.push(...shift.map(x=>x+(1<<i)));
     for(let i=0;i<2;i++)if(H>>i&1)shift.push(...shift.map(x=>x+(8<<i)));
     for(const s of shift)f[g+s]++;
    }
    let sum=0,max=0;
    for(const b of f){
     sum+=b;const t=sum+b,[p,q]=minima[H];
     if(t*q<max*p)minima[H]=[t,max];
     max=Math.max(max,t);
    }
   }
  }
 }
 return [profiles,minima];
}
const x=check([2,2,1],0),y=check([2,2,2],1<<3);
if(JSON.stringify(x)!=='[329,[[8,9],[16,17],[8,9],[32,33]]]'||
   JSON.stringify(y)!=='[443,[[8,9],[8,9],[8,9],[8,9]]]')throw Error('roster');
console.log(x,y);
~~~

The pin guard genuinely matters for this proof. At capacity \((2,2,2)\) without it, the base \(B=137^2\), residual \(r=(0,0,1)\), has, with neither higher bit, only the restoration \(17^2\) with the optional weights 1 and 2 on the three low labels. Its relative exact-grade contribution falls from 5 at grade 7 to 4 at grade 8; adding higher bits can remove that specific loss, but no uniform \(8/9\) comparison follows from this group alone. This is a loss of the grouped certificate, not an example violating the full totient conjecture: an outside base may already contribute at the same grades.

The residual model is analogous to keeping the actual support of a [separating-profile budget](https://github.com/eliottcassidy2000/math/commit/8dafaf6e0697254484ad6f881eee6ef2b466200b) rather than substituting a count of all nominal labels. Here the underlying capacity is supplied by actual predecessor factorizations. Extending the sharp bounds when 137 is pinned, or when the first two odd rows can spend at least three copies, would need additional legal replacements or a grouping that changes a pinned carrier's exponent.
