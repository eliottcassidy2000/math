# Six-edit local-Cramér safety with exact final restoration through rank 600

2026-12-22. Extend [Gauss's five-label viability certificate](https://github.com/eliottcassidy2000/math/blob/cb66effb7d9373920a17197aec8f435104eee6af/research/gauss-gilbreath-local-cap-five-label-safety-with-restoration-viability.md) and [Riemann's three-label safety](https://github.com/eliottcassidy2000/math/blob/d08ac220b678bba4c2f2e16a8e515eacc885cb01/research/riemann-gilbreath-local-cramer-three-label-edit-safety-600.md). Same exact index convention p[0]=3, true prefix through 11, every substituted numeric label odd and coprime to 15 with genuine indexed mod4 color, strict increase, global gap<=154 and local gap<=floor(log²(left)). The tape agrees with actual primes for all ranks beyond 600. **At most six changed numeric labels cannot produce a new leading failure**, and every legal nonreference diagonal merges back into the entire true right diagonal by rank 632.

Independent replay results:
|edit budget|retained transitions|peak bank|reference merges|final merge|
|---:|---:|---:|---:|---:|
|5 (Gauss)|1,006,551|9,038|5,413|632|
|6|2,590,971|24,524|7,924|632|

No hot retained apex and zero ambiguous exact local-cap floors. The scope is a finite perturbation safety result relative to the genuine actual diagonal; it neither establishes the global prime wall nor makes an assumption of consecutive primality for the counterfeit labels. It shows the smallest permissible perturbation capable of producing a new wall failure in this bounded-edit model must contain at least seven changed labels. Equality of the entire restored diagonal (not a finite window or just parity) propagates through the common genuine future.

## Exact pruning
The positional viability predicate keeps (j,x,remaining edits). The first actual numerical label must be reachable within the remaining budget plus one step; otherwise no final restoration is possible. Enumerating those intervening legal values gives an exhaustive recursive test. Independently the forward diagonal update stores the actual integer right diagonal and minimal cost for every pair (current x, diagonal). Equal marks have identical future transitions, and a smaller cost dominates larger cost. At no point is parity or a beam used to prune a legal continuation. Log² floor is bounded through the two-sided atanh rational series, as in the pinned source. The case of an apparent hot apex exhausting its edit budget without restoring actual labels is intentionally rejected.

## Three additional historical mechanisms
- [March tournament parent tree and deletion collision accounting](https://github.com/eliottcassidy2000/math/commit/fec6827ee319f0af8cc78a874f874a70da780dcc) emphasizes actual parent fingerprints and multiplicities rather than graph endpoints. Here identical full forward diagonals at the same numeric label give a proven equivalence of all continuation trees; we do not assume all tournament parent fingerprints distinguish isomorphism classes.
- [July lonely-runner exact interval engine and boundary counterexample](https://github.com/eliottcassidy2000/math/commit/2c09245a4eca6933c6ba12116e74ada20aa749f5) exposed a false positive assertion by including the omitted admissibility boundary. The restoration constraint is exactly such a boundary: local hot diagonals alone are not valid countermodels.
- [October independent Collatz audit](https://github.com/eliottcassidy2000/math/commit/9c20eca2c442870b768ddba7e7adf6ec83fbf7e7) distinguishes a family recurrence from the conditions for genuine continuation, including actual carry rather than a residue marginal. The fixed true exterior and stateful viability check enforce the physical continuation here.

## Replay
The source's JS function body with all three budget constants changed to six was executed independently. Returned object:
```
{"passed":600,"through":632,"check":2590971,"maxBank":24524,"merged":7924,"ambig":0}
```
Complete function body:
```js
const N=600,lim=20000,F=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!F[i])for(let j=i*i;j<=lim;j+=i)F[j]=1;
for(let i=3;i<=lim;i+=2)if(!F[i])p.push(i);
const scale=1000000000000n;
function lu(a,b){let lo=0n,hi=0n,aa=a,bb=b;
 for(let j=0;j<12;j++){let den=BigInt(2*j+1)*bb,num=2n*scale*aa;
 lo+=num/den;hi+=(num+den-1n)/den;aa*=a*a;bb*=b*b}
 let num=2n*scale*aa*b*b,den=25n*bb*(b*b-a*a);hi+=(num+den-1n)/den;
 return [lo,hi]}
let l2=lu(1n,3n),caps=new Uint8Array(lim+1),ambig=0;
for(let x=11;x<=lim;x+=2){let k=31-Math.clz32(x),b=1n<<BigInt(k),l=lu(BigInt(x)-b,BigInt(x)+b);
 let lo=BigInt(k)*l2[0]+l[0],hi=BigInt(k)*l2[1]+l[1];
 let a=lo*lo/(scale*scale),c=hi*hi/(scale*scale);ambig+=a!==c;caps[x]=Math.min(154,Number(c))}
function upd(d,v){let a=new Uint8Array(d.length+1);a[0]=v;for(let i=0;i<d.length;i++)a[i+1]=v=Math.abs(v-d[i]);return a}
const key=a=>String.fromCharCode(...a);
const memo=new Map;function restore(j,x,r){let ky=j+':'+x+':'+r;if(memo.has(ky))return memo.get(ky);let nxt=p[j+1],hi=x+caps[x];if(nxt>x&&nxt<=hi){memo.set(ky,[]);return []}if(r&&j+1<=N){let lo=x+1;for(let y=lo+((nxt%4-lo%4+4)%4);y<=hi;y+=4){if(y===nxt||y%3===0||y%5===0)continue;let z=restore(j+1,y,r-1);if(z){let out=[[j+1,y],...z];memo.set(ky,out);return out;}}}memo.set(ky,null);return null;}
let d=new Uint8Array(0),bank=[],check=0,maxBank=0,merged=0;
for(let j=1;j<=3;j++)d=upd(d,(p[j]-p[j-1])/2);
for(let j=4;j<=N+250;j++){
 let old=d;d=upd(d,(p[j]-p[j-1])/2);let dkey=key(d),
 all=j<=N?[{x:p[j-1],d:old,k:0,ed:[]},...bank]:bank,now=new Map;
 for(let s of all){let lo=s.x+1,hi=s.x+caps[s.x],v0=lo+((p[j]%4-lo%4+4)%4),force=s.k===6||j>N;
 for(let x=force?p[j]:v0;x<=hi;x+=force?1e9:4){
 if(x<lo||x%2===0||x%3===0||x%5===0)continue;
 let cost=s.k+(x!==p[j]);if(cost>6||cost===0)continue;
 let rest=restore(j,x,6-cost);if(!rest)continue;let a=upd(s.d,(x-s.x)/2);check++;
 let ed=x===p[j]?s.ed:s.ed.concat([[j,x]]);
 if(a.at(-1)>=2)return {j,ed,rest,apex:a.at(-1),check,maxBank};
 let ak=key(a);if(x===p[j]&&ak===dkey){merged++;continue}
 let ky=x+":"+ak,o=now.get(ky);if(!o||o.k>cost)now.set(ky,{x,d:a,k:cost,ed});
 }}
 bank=[...now.values()];maxBank=Math.max(maxBank,bank.length);
 if(j>N&&!bank.length){
  if(ambig)throw Error('ambig');
  return {passed:N,through:j,check,maxBank,merged,ambig};
 }
 if(j===N+250)throw Error("not merged");
}


```

Next: at budget seven the same exact state machinery is applicable. A hot witness must report its explicit positional restoration, not just first apex. A larger rank window or a stronger wheel requires fresh exact replay.
