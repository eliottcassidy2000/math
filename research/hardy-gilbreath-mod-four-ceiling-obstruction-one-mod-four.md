# Modulus four never attains the rounded fractional bound at distance 1 mod 4

For the four-mask fixed-bank model, when D=1 mod 4 the optimum always exceeds ceil(7D/4). At D=5 or 9 mod 24 it is exactly ceil(7D/4)+1. This is an all-distance lower obstruction for six residue classes at once, not a claim about the unresolved next ceiling in the other four.

Use [the strictly positive six-orbit dual and rational left inverse](https://github.com/eliottcassidy2000/math/blob/ba5a08cd8029673b58ee7eca1c66fe398731c7e7/research/hardy-gilbreath-mod-four-explicit-block-extraction-164.md). At the proposed length n=ceil(7D/4) the entire weighted slack budget is only 24. Each unsupported row loses at least 16 units of witness capacity, so at most one is possible. For each supported multiplicity, the exact left inverse bounds the absolute deviation from D times its primitive proportion: divide each possible error coefficient by its positive price and multiply the largest ratio by 24. The existing rational denominator is 10944.

For D=24k+r, translate the supported multiplicities by **subtracting k primitive blocks formally**. Some coordinates can become negative; the proof does not assume a bank can actually be subtracted. The tight pairs all lose exactly 24k and the total count loses 42k. Hence the bounded deviation intervals, the permitted outside row (if any), and all tight inequalities reduce to an integer feasibility check on the remainder r. Keeping every tight pair inequality rules out a candidate in all six cases, even without imposing the loose pair inequalities. This is stronger than checking aggregated distances by orbit.

The [verified residue banks](https://github.com/eliottcassidy2000/math/blob/62adbc7cdd79bf25d8d6765a9fd335b07db7a52d/research/gilbreath-mod-four-one-sided-integral-extraction-122.md) give 10 reads at distance 5 and 17 at distance 9. Adding primitive 42-report blocks proves the two exact residue classes.

## Exact replay addendum

Append this to the integer certificate in the cited left-inverse note, using its A,F,B,I,w,gap,den,prim.

```js

if(Math.min(...gap.slice(15))<=12)throw Error("multiple unsupported");
for(let r=1;r<24;r+=4){
 const n=Math.ceil(7*r/4);
 const S=24,L=[],U=[];
 for(let j=0;j<15;j++){
   const v=B[j],nume=[],dem=[];
   for(let k=0;k<I.length;k++){nume.push(Math.abs(v[k]));dem.push(den*w[k]);}
   for(let k=15;k<F.length;k++){nume.push(Math.abs(v.reduce((s,x,i)=>s+x*A[I[i]][k],0)));dem.push(den*gap[k]);}
   let best=0;for(let k=1;k<nume.length;k++)if(nume[k]*dem[best]>nume[best]*dem[k])best=k;
   const p=prim[j],e=S*nume[best],d=dem[best];
   L[j]=Math.ceil((r*p*d-24*e)/(24*d));U[j]=Math.floor((r*p*d+24*e)/(24*d));
 }
 const l=[],u=[];l[15]=u[15]=0;for(let j=14;j>=0;j--){l[j]=l[j+1]+L[j];u[j]=u[j+1]+U[j];}
 const caps=Array(16);caps[15]=I.map(()=>0);
 for(let j=14;j>=0;j--)caps[j]=I.map((i,k)=>caps[j+1][k]+U[j]*A[i][j]);
 for(let o of [-1,...gap.flatMap((g,i)=>g>0&&g<=24?[i]:[])]){
  const v=I.map(i=>o<0?0:A[i][o]),T=n-(o>=0);
  function dfs(j,tot){
   if(T<tot+l[j]||T>tot+u[j]||v.some((z,k)=>z+caps[j][k]<r))return false;
   if(j===15)return true;
   for(let t=L[j];t<=U[j];t++){
    for(let k=0;k<I.length;k++)v[k]+=t*A[I[k]][j];
    const win=dfs(j+1,tot+t);
    for(let k=0;k<I.length;k++)v[k]-=t*A[I[k]][j];
    if(win)return true;
   }
   return false;
  }
  if(dfs(0,0))throw Error("ceiling candidate "+r);
 }
}
```

This is a finite modular reporting theorem; it gives no arithmetic estimate for prime masks.
