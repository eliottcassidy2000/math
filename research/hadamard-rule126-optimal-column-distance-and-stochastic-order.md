# The Rule 126 crossing law is stochastically left of the panel law

The [number of columns changed](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md) and the total column distance are different metrics. At width 2^k, compare crossing triples (source) with ordered within-panel triples (target), both grouped by the same physical offset. **Every prefix contains at least as much source mass as target mass.** Hence there is a bijection never moving left, and the minimum sum of physical column distances E_k equals the difference in their first column moments. Exactly,
```
Σ E_k z^k = 2 z^2 / ((1−z^2)(1−6z−8z^2)).
```
The initial costs are 0,0,2,12,90,636,4538. The mean minimum distance divided by the width tends to 2/(4rho²−1), where rho=(3+sqrt(17))/2, about 4.02%.

**Prefix proof.** Write D for source minus target, of total zero. The linked signed carry certificate says: on the lower half 0, D is componentwise nonnegative and has total 2 C_(k−2); sector 11 repeats the previous width's entire upper half by removal of a high 1; sector 10 has three nonpositive consecutive bands and then a final nonnegative band 1011 of mass 2 C_(k−4), for k>=4. Here C_j is either total load at width 2^j. Use induction and test suffixes instead of prefixes. A suffix starting in sector 11 is nonpositive by induction. A suffix starting in sector 10 gains at most 2 C_(k−4) from that sector, then pays the full sector-11 deficit 2 C_(k−3), so it is nonpositive. A cut in sector 0 has nonnegative prefix directly. The first four widths are immediate from the same carry table. Sorting individual triples by column and matching equally ranked triples gives a bijection whose target column is never smaller. Every bijection's distance is at least its signed change in column sum; this one attains equality.

**Moment certificate.** Keep N_k, the row vector counting all k-bit paths with a factor 2^k, and W_k, the row vector summing their physical offset values. With T=T_0+T_1, the updates are N_(k+1)=2 N_k T and W_(k+1)=W_k T+N_k T_1. Apply the signed terminal to W_k with the minus sign. This is a 34-dimensional constant transfer. The code verifies the four initial terms and 34 consecutive zero discrepancies for the recurrence of the displayed generating function. Cayley–Hamilton extends the certificate to all widths. Finally the coefficients equal 2 times the sum of 2^j C_j over j=k−2,k−4,...; dividing by 2^k C_k gives the limit. This is the public fixed Rule 126 orbit, not a Rule 30 claim.

```js
const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});
const delta=cross.map((x,i)=>x-panel[i]);
const T=(v,b)=>E.map(r=>r.reduce((z,[x,j])=>z+(b===undefined||b===x?v[j]:0n),0n));
const amount=[];
let N=S.map((_,i)=>i===0?1n:0n), W=S.map(()=>0n);
for(let k=0;k<=38;k++){
 amount.push(W.reduce((s,w,i)=>s-w*delta[i],0n));
 const n=N.map(()=>0n),w=W.map(()=>0n);
 for(let i=0;i<S.length;i++)for(const [x,j] of E[i]){n[j]+=2n*N[i];w[j]+=W[i]+BigInt(x)*N[i];}
 N=n;W=w;
}
if(amount[0]||amount[1]||amount[2]!==2n||amount[3]!==12n)throw Error("initial");
for(let k=4;k<4+2*S.length;k++)if(amount[k]-6n*amount[k-1]-9n*amount[k-2]+6n*amount[k-3]+8n*amount[k-4])throw Error([k,amount[k]]);
console.log(amount.slice(0,15).map(String));
```
