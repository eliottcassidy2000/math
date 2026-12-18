# 53 rows suffice for the checked mod-8 Gilbreath aliases

[Cauchy's mod-8 upper cutoff and replay](https://github.com/eliottcassidy2000/math/blob/b91006b4dced5e87758606c4be82494bad4d5b5a/research/cauchy-gilbreath-first-rigid-gate-mod8-terminal-alias-cutoff.md) rejects every harmful larger last-label replacement from 13 through 139,999. This gives a different exact certificate: the set of current values of all still-compatible replacements always forms one arithmetic interval, and the first row where it becomes a singleton tells us how deep the mod-8 reads have to go to merge with the true right diagonal.

After the initial gap, divide even entries by two. Start with the true half-gap and all larger integers congruent to it modulo s=M/2, where M is the power-of-two precision for the original triangle (M=8 here). At a fold z↦|z−a|, retain only outputs congruent to the true output mod s. Each half of the absolute value either passes wholly or fails wholly by its signed residue; clip its interval at a. If both signs pass then the signed residue is self-negative, either zero or s/2. In that case, when both halves have points, the nearest reflected values are equal, so the two output intervals with stride s unite into one. This also works with an unbounded upper endpoint. Once the compatible interval is a singleton it equals the true value; all later apices are forced without reading more rows. The comparison ledger is automatic on the earlier moving right diagonal (same-parity inputs). On the final gate the mark forces equality of the apex when the even parent is 0; the only other verified wall case has even parent 2, and our replay treats precisely that case.

Among the 6,493 wall steps with final parents (1,2) through 139,999, the two exceptions are true endpoints 5 and 11. The other 6,491 all reach a singleton by depth **53**, with equality at the endpoint **25,523**, preceded by 25,471. This is sharp for interval coalescence in this finite census, not an optimality claim over other observers or a bound for all later primes. It gives a way to test a growing row cutoff while guarding against the unbounded mod-4 aliases.

```js
const replay = () => {

const lim=140000, bits=new Uint8Array(lim+1).fill(1);bits[0]=bits[1]=0;
for(let p=2;p*p<=lim;p++)if(bits[p])for(let j=p*p;j<=lim;j+=p)bits[j]=0;
const P=[];for(let i=2;i<=lim;i++)if(bits[i])P.push(i);
const hist={},max=[0];
const M=[8],fail=M.map(()=>[]),pin=M.map(()=>0);
let d=new Int32Array(P.length),row=d.slice();d[0]=2;
const mod=(a,s)=>(a%s+s)%s;
for(let n=1;n<P.length;n++){
 let u=P[n],before;row[0]=u;
 for(let j=0;j<n;j++){before=u;u=Math.abs(u-d[j]);row[j+1]=u;}
 if(n>=2&&d[n-1]===1&&before===2){
  for(let k=0;k<M.length;k++){
   const s=M[k]/2;let seen=0;let l=(P[n]-P[n-1])/2,h=Infinity;
   for(let j=1;j<n-1&&l<h;j++){
    const a=d[j]/2,b=row[j+1]/2;
    const pos=mod(l-a-b,s)===0,neg=mod(a-l-b,s)===0;
    let lo=Infinity,hi=-Infinity;
    if(pos){const x=Math.max(l,a+mod(l-a,s));if(x<=h){lo=x-a;hi=h-a;}}
    if(neg){const x=Math.min(h,a-mod(a-l,s));if(x>=l){lo=Math.min(lo,a-x);hi=Math.max(hi,a-l);}}
    if(lo>hi)throw Error('lost true image');
    l=lo;h=hi;seen=j+1;
   }
   if(l<h&&h>1)fail[k].push(P[n]);else if(l===h){pin[k]++;hist[seen]=(hist[seen]??0)+1;if(seen>max[0])max.splice(0,max.length,seen,P[n],P[n-1]);};
  }
 }
 [d,row]=[row,d];
}
return {M,counts:fail.map(x=>x.length),first:fail.map(x=>x.slice(0,10)),pin,hist,max};
};
console.log(replay());
```
