# Eight consecutive marked Walsh weights correct one bad report

This is a fault-tolerant extension of [Euler's common-amplitude shell classification](https://github.com/eliottcassidy2000/math/blob/cd9feff71332939604bd05a1ba3b3acdff23fa6b/research/krawtchouk-projective-three-degree-shell-classification.md). It is about marked cube shells and exact scalar reports, not about observing eight Gilbreath prime windows.

Let m≥7 be the cube dimension and u=m−2j the signed shell address. Write P_k(u)=k!K_k(j;m). A report at weight k is a P_k(u), where the same unknown nonzero scalar a is used throughout. Work over the reals (or over the rationals); retain the signs. The prefix of weights **0 through 7** identifies both u and a even if one report is arbitrarily wrong. This bound on the initial consecutive prefix is sharp uniformly, including for triangular cube dimensions. This does not claim optimality among arbitrary non-prefix banks or adaptive queries.

## Proof

The monic recurrence is P_0=1, P_1=u, P_(k+1)=uP_k−k(m−k+1)P_(k−1). Distinct amplitudes at the same address differ wherever P_k is nonzero. Consecutive degrees cannot both vanish, by backward recurrence to P_0, so this gives at least four mismatches on the eight-read prefix.

Now suppose u≠v. If three consecutive reads agree then subtracting the two recurrences forces the common **middle** read to be zero. Four consecutive matches would give adjacent zeros, impossible. Suppose for contradiction that there are at most two mismatches:

- Reads 0 and 1 cannot both agree, since together they determine the amplitude and address. They cannot both disagree, since 2 through 5 would agree consecutively.
- If 0 disagrees, avoiding the four-match runs 1–4 and 4–7 forces the other mismatch to be 4. The equal reads 1,2,3 then force P_2(u)=P_2(v)=0. Thus u²=v²=m, v=−u, and matching degree 1 forces opposite amplitudes. Degree 6 cannot agree: on u²=m one gets P_6=16m(m−1)(m−4)≠0.
- If 1 disagrees, the other mismatch is 4 or 5, since it must hit both 2–5 and 4–7. Degree 0 agrees (equal amplitudes) and degree 2 agrees (v=−u). Degree 3 agrees, so u²=3m−2. At that nonzero address P_4=−3(m−2)P_2≠0, P_5=uP_4≠0 and P_7=−8(m−6)uP_4≠0. Both degrees 5 and 7 must therefore disagree.

The distance is at least three, so at most one report can be corrected uniquely. A decoder enumerates the m+1 addresses, proposes an amplitude from each read for which P_k at that address is nonzero, and retains the only candidate disagreeing at most once. There are at least four nonzero coefficients at each address so a clean proposing coordinate always exists.

For sharpness take m=66 and u=±14 (shells 26 and 40), with the same amplitude. Even degrees match and degree 3 vanishes. On weights 0–6 they differ only at weights 1 and 5; one corrupted report from each can therefore give the same received word. Adding weight 7 gives distance exactly three. This is the same Pell cancellation that was formerly a complete projective ambiguity, here appearing as the sharp fault-correction witness. No condition on prime gaps or the Gilbreath wall is implied.

## Independent finite replay

For each address pair, group nonzero-coordinate ratios by exact cross multiplication, counting common zeros separately. Also test unequal amplitudes at the same address.
```js
const scan=(M,L)=>{let min=Array(L+1).fill(Infinity), wit=[];for(let m=L;m<=M;m++){const rows=[];for(let u=-m;u<=m;u+=2){const a=[1n,BigInt(u)];for(let k=1;k<L;k++)a.push(BigInt(u)*a[k]-BigInt(k*(m-k+1))*a[k-1]);rows.push([u,a]);}for(let i=0;i<rows.length;i++){const [u,a]=rows[i];let d=0;for(let k=0;k<=L;k++){if(a[k])d++;if(d<min[k]){min[k]=d;wit[k]=[m,u,u,"unequal amplitude"];}}for(let j=0;j<i;j++){const [v,b]=rows[j];let zz=0, max=0,cc=[];for(let k=0;k<=L;k++){if(!a[k]&&!b[k])zz++;else if(a[k]&&b[k]){let o=cc.find(c=>c[0]*b[k]===c[1]*a[k]);if(o)o[2]++;else{cc.push([a[k],b[k],1]);o=cc.at(-1);}max=Math.max(max,o[2]);} const d=k+1-zz-max;if(d<min[k]){min[k]=d;wit[k]=[m,u,v,cc.find(c=>c[2]===max)?.slice(0,2).map(String)];}}}}}return {min,wit}};
const answer=scan(160,10);
if(answer.min[6]!==2||answer.min[7]!==3)throw Error("prefix distance");
console.log(answer);
```
