# Marking the entrance turns two Gilbreath span slopes into six

In the [sharp width-thirteen mod-five tent](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md), prescribe the first label u modulo 30, coprime to 30. At 3 and 5 require each of the fourteen labels to avoid zero in that same frame; at 7, 11, 13 retain unmarked admissibility. The normalized phase is (x,y)=(s/u mod 3,s/u mod 5). The table gives the unique eventual template and its half-slope T, as (word,T):

| x / y | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 0 | (155,25) | (155,25) | (155,25) | (341,29) | (155,25) |
| 1 | (812,38) | (812,38) | (120,117) | (812,38) | (812,38) |
| 2 | (87,31) | (211,53) | (87,31) | (903,117) | (87,31) |

Thus the eventual full-span slopes are 50,58,62,76,106,234. The effect can change the coefficient of s, not merely the periodic intercept. For example, with u=1 and s=7 mod 15 the slope is 234 instead of the unmarked 62. Forgetting the anchor takes a minimum over allowable starting phases and recovers the two-slope reading. When 7, 11 or 13 divides s it forces m=0 there, but that never changes the table.

## Verification and exact cutoff in the u=1 chart

Multiplying by u^{-1} in the marked field sends the first label to 1 and rescales both s and m. For feasibility, testing all m at a prime leaves just x and y at the two marked primes. Unmarked nonzero scales at each other prime are equivalent by multiplying all labels by the inverse scale. If the scale vanishes at any wheel prime, the fourteen offsets exhaust the field unless m vanishes too. These are separate CRT conditions on the **same** m. The replay checks the table across every residue mod 15015, including checking uniqueness among all 1024 templates. The least legal translation M of its winner is the periodic correction via span 2sT+26M. For each residue the shared lower bound m≥D=gcd(s,15015) gives candidate cutoff 13(M−D); no other template can tie beyond it.

In the u=1 chart there are 62 strict exceptions and two ties where the predicted value is right but the predicted winner is not unique. The exact onset is **s=29602**. At the last exception s=29601, word 598 has span 1550406 versus the eventual formula’s 1558128. The cutoff refers to admissible spans only; it makes no claim for consecutive primes or for Gilbreath’s conjecture.

## Replay

```js
const P=[3,5,7,11,13],L=15015,I=[0,1,2,3,4,5,5,4,3,2,1,0];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:1024},(_,w)=>{
 let z=[0],j=0;for(const t of I)z.push(z.at(-1)+(t?((w>>j++&1)?t:-t):0));let h=Math.min(...z);z=z.map(x=>x-h);
 return {w,z,T:z.reduce((a,b)=>a+b,0), masks:P.map(p=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,m)=>{let t=0,A=1;for(const x of z){t=(t+2*(m+s*x))%p;A|=1<<t;}return A!==(1<<p)-1;}).reduce((a,x,m)=>a+(x?(1<<m):0),0)))};
});
for(const b of W)for(let i=0;i<2;i++){const p=P[i];b.masks[i]=Array.from({length:p},(_,s)=>{let mask=0;for(let m=0;m<p;m++){let t=1,ok=true;for(const x of b.z){t=(t+2*(m+s*x))%p;if(!t){ok=false;break;}}if(ok)mask|=1<<m;}return mask;});}
const tab=[[155,155,155,341,155],[812,812,120,812,812],[87,211,87,903,87]];
const pass=(v,s,m)=>P.every((p,i)=>v.masks[i][s%p]>>(m%p)&1);
let bad=[],ties=[],checks=0,cut=0;
for(let r=1;r<=L;r++){
 const D=gcd(r,L),a=W[tab[r%3][r%5]];if(!P.every((p,i)=>a.masks[i][r%p])||W.some(b=>b!==a&&b.T<=a.T&&P.every((p,i)=>b.masks[i][r%p])))throw Error("bad minimum "+r);let m=D;while(!pass(a,r,m))m+=D;
 if(m>L)throw Error("CRT");
 cut=Math.max(cut,13*(m-D));
 for(let s=r;s<=13*(m-D);s+=L){
  let best=s*a.T+13*m,out=[[a.w,m]];
  for(const b of W){
   if(b===a||!P.every((p,i)=>b.masks[i][r%p]))continue;
   if(b.T<=a.T)throw Error("bad slope");
   for(let j=D;s*b.T+13*j<=best;j+=D){
    checks++;if(!pass(b,r,j))continue;
    let score=s*b.T+13*j;
    if(score<best){best=score;out=[];}out.push([b.w,j]);break;
   }
  }
  if(out[0][0]!==a.w)bad.push({s,value:2*best,prior:2*(s*a.T+13*m),out});
  else if(out.length>1)ties.push({s,value:2*best,out});
 }
}
bad.sort((a,b)=>a.s-b.s);ties.sort((a,b)=>a.s-b.s);
if(bad.length!==62||ties.length!==2||bad.at(-1).s!==29601||bad.at(-1).value!==1550406||ties.at(-1).s!==5577)throw Error("threshold mismatch");
console.log(JSON.stringify({cut,checks,miss:bad.length,nties:ties.length,last:bad.at(-1),lastTie:ties.at(-1)}));
```
