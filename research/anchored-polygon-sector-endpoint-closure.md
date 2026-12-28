# Two endpoint conventions exactly detect nonregular anchored polygons

For exactly P distinct points on the circle, one of them physically anchored at 0, use the P sectors with endpoints \(j/P\). Read this same anchored grid twice: once with **left-closed, right-open** sectors, once with **left-open, right-closed** sectors. Then both grids are fully occupied **if and only if** the point set is exactly the regular anchored P-gon. Equivalently, one of these two reads detects every strict maximum gap \(>1/P\), with no height cutoff or shifted mesh.

Proof: each grid has exactly one mark per sector if it covers, since there are P marks. Let \(t_j\) be the number in the open \(j\)-th gap between grid endpoints, and \(b_j\) the number on boundary \(j/P\). Full cover for both conventions says \(t_j+b_j=t_j+b_{j+1}=1\). Thus all \(b_j\) agree, and the anchor forces them all to be one. Conversely the regular polygon obviously covers both. If repeated marks are allowed but counted separately, simultaneous cover already forces every boundary to have one mark by the same argument. A single fixed convention does not suffice: keep 0 and move every other regular point a common small positive displacement for the left-closed grid, or a small negative displacement for the right-closed one.

## Exact tuning of an arbitrary one-convention bank

Here is a quantitative extension of the [peer's regular-polygon narrow-layer result](https://app.slack.com/archives/C0CR5PHT4LR/p1798420545815869). For arbitrary P-speed motions, subtract the smallest speed and divide all differences by their gcd (changing the time parameter by that integer preserves full-circle Lebesgue measure). Let the resulting speeds have minimum zero and maximum H. Use any finite bank of sector offsets on the circle of length \(a=1/P\), with largest cell width
\(\Delta_*<1/[P(P-1)H]\). Use just the left-closed convention. Let \(c_0\) be the width of the offset cell straddling zero, taking the cell to its **right** if zero is a sampled offset. Then its missed time mass is exactly
\[
 \begin{cases}
 \varphi(P)c_0/H,&\text{the normalized speeds are complete modulo }P,\\
 0,&\text{otherwise.}
 \end{cases}
\]
The width of the largest cell only enforces localization; the actual loss is determined by the one cell containing the anchor. For equally spaced offsets this recovers the peer's exact answer. With more than \((P-1)H+1\) shifts one can make \(c_0\) arbitrarily small by clustering just one pair of shifts near zero, distributing the other cells below the localization threshold. The second endpoint convention eliminates that residual altogether and also works outside the narrow layer.

To verify the localization: any missed strict gap has maximum at most \(a+\Delta_*\), because a longer single empty-sector-offset interval would intersect the bank. Label points by their order from zero, and write normalized \(w_i t=q_i/P+e_i\) with integer \(q_i\) and the corresponding lift error. Both \(|e_i|\) and \(|e_i-e_H|\) are at most \((P-1)\Delta_*\), by summing successive gap errors that each have upper bound \(\Delta_*\) and total zero. Consequently
\[
 |Hq_i-w_iq_H|=P|H e_i-w_i e_H|
 \le P\{(H-w_i)|e_i|+w_i|e_i-e_H|\}<1.
\]
The determinants are integers, hence zero, so the projected exact center is \(t_0=j/P\) by the normalized gcd-one condition. The distinct ranks require the complete residue set and a unit j modulo P.

Near this center put \(s=t-t_0\), so \(e_i=w_i s\) in the same order. For any sorted P-mark configuration with gap errors written as consecutive differences of the cyclic deviation list, the empty-sector offsets project to the intervals \((e_i,e_{i+1}]\) of positive rise. Their real union is exactly \((\min e_i,\max e_i]\): walking cyclically from a minimum to a maximum crosses every level in that half-open interval from below. Thus in the local collar the bad offsets are the projection of \((0,Hs]\) for \(s>0\) and \((Hs,0]\) for \(s<0\). The nearest positive shift to zero and the nearest nonpositive one have distances summing to \(c_0\); respectively they detect when \(Hs\) reaches the right distance or \(-Hs\) exceeds the left distance (endpoint discrepancies do not affect measure). All points in these missed subintervals are indeed in the localized narrow layer, because their largest gap excess is at most \(H|s|\le\Delta_*\). There are \(\varphi(P)\) disjoint centers. This proves the formula including its half-open endpoint convention.

The exact two-read statement is only for exactly P marks at P sectors. If more marks are present, simultaneous occupancy need not imply all gaps are at most \(1/P\). For example \(P=3\) with points \(0,1/10,2/5,9/10\) occupies all sectors under both conventions but has a gap of \(1/2\).

## Finite check of the uniform-bank special case

The integer replay below tests five founders, including composite P and a missing-residue case, at zero offset and at two fractional offsets. It checks 166,017 strict-gap grid points.

```js
function replay(w,Q,offset){const P=w.length,H=w.at(-1),M=3*P*Q*H;if(Q<=(P-1)*H)throw Error('window');
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const complete=new Set(w.map(x=>x%P)).size===P;
 let checks=0, missed=0;
 for(let t=0;t<M;t++){
 const x=w.map(v=>v*t%M).sort((a,b)=>a-b);const g=Math.max(...x.map((y,i)=>(x[i+1]??M+x[0])-y));
 if(g<=M/P) continue; let detected=false;
 for(let k=0;k<Q;k++){
 const u=(3*k+offset)*H, mask=x.reduce((a,y)=>a|(1<<Math.floor((((y-u)%M+M)%M)*P/M)),0);
 if(mask!==(1<<P)-1){detected=true;break;}
 }
 let pred=false;
 if(complete){const j=Math.round(t*P/M);const z=t-j*M/P;
 if(gcd(j%P,P)===1)pred=offset===0?(z>0&&z<3):(z>0&&z<offset)||(z<0&&-z<=3-offset);}
 if(pred===detected)throw Error([w,Q,offset,t,g,pred,detected].join(","));
 if(pred)missed++;
 checks++;
 }return [checks,missed];}
for(const [w,Q] of [[[0,1,2],7],[[0,1,2,7],23],[[0,1,2,3,9],37],[[0,1,2,3,4,5,13],80],[[0,1,2,3,4,5,14],90]])for(let i=0;i<3;i++)console.log([w,Q,i,replay(w,Q,i)]);
```

Archive lenses: [source-sink polygon closure](https://github.com/eliottcassidy2000/math/blob/760728806611c1acb9ae1782666c9c80d71f5431/07-reflections/the-apex-arc-source-sink-closes-the-polygon-and-is-the-lrc-gap-s530.md) keeps the final cyclic edge; [polygon rigidity caveat](https://github.com/eliottcassidy2000/math/blob/760728806611c1acb9ae1782666c9c80d71f5431/05-knowledge/hypotheses/HYP-2125-vt-trienerment-polygon-rigidity.md) distinguishes literal geometric regularity from weaker symmetry; [calibrated anchor geometry](https://github.com/eliottcassidy2000/math/blob/760728806611c1acb9ae1782666c9c80d71f5431/research/tournament-clock-calibrated-noise-extra-references.md) distinguishes actual named gap endpoints from a coarser measurement. This is a narrow sampling statement, not an unrestricted Lonely Runner inequality.
