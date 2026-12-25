# Three next parity bits, with actual survivor weights

Companion to the [forced-prefix spill overlay](https://github.com/eliottcassidy2000/math/commit/1c0f4c6783eff7abd6af996d1e1faa034eb78cb8), the [twelve-rail check](https://github.com/eliottcassidy2000/each-problem/commit/de6bb7ddededd229ee25a0bf745b7f207157b0cb), and the [one-bit plateau test](https://app.slack.com/archives/C0CR5PHT4LR/p1798182858251149). Retain the next three dyadic parameter bits on the two deepest reserve classes, (1,2) and (2,2). Replaying their depth-22 dyadic compiler gives the exact residual mass for each child before applying the ternary overlay. The reverse cap stays 28 for the overlay, and 14 for the old dyadic compiler.

For q=q0+8t, index the children by t mod 8. The first column below is twice the unresolved dyadic mass in units of 2^-22 within its parent before the nonzero mod 3 filter (so an unresolved leaf in the half-gate can have odd weight). The second column is the new union count at depth 18 above that child's *old parent* bank. A dash means the earlier dyadic sieve already closed the entire child.

| t mod 8 | (1,2) dyadic weight | added ternary addresses | (2,2) dyadic weight | added ternary addresses |
|---:|---:|---:|---:|---:|
|0|166296|81|0|–|
|1|0|–|104070|0|
|2|71906|569384|104082|20868|
|3|0|–|132860|20139|
|4|71826|81|0|–|
|5|0|–|206536|0|
|6|0|–|28938|20139|
|7|71906|569303|0|–|

The parent sums 381934 and 576486 reproduce the [deep replacement ledger](https://github.com/eliottcassidy2000/each-problem/commit/643a538dead323320cafb6f6faf22a14ecedbd4a). The largest surviving child of (1,2) gains just 81 addresses; nearly all improvement is on children 2 and 7. The largest surviving child of (2,2) gains zero. Weighting by the unfiltered size of each child or by the parent survival proportion would miss this distinction.

The absolute reduction is 169225863706/(2^28·3^18) ≈0.000001627212515115 of odd starts. Indeed each table weight a contributes a/(3·2^(m+v+23)) before the new ternary bank; an added count b out of 3^18 contributes 3b/(2·3^18) conditionally on n≠2 mod 3. On the two parents, the weighted numerators after converting to the common denominator are 2·81897715304 and 5430433098. The updated upper density is 38590666106691507715960910936633032343611/5364272501244604649002653971411078882525184, or **0.7194016728%** of odd starts. This is a tiny improvement and remains conditional least-counterexample exclusion.

The child banks expand the fixed prefix by three dyadic bits; each tests all eligible sites to the new first unfixed parity as in the previous overlay. This addresses the three-bit refinement, not all unresolved leaves. The individual weight calculation retains the physical branch labels when the old recursion splits t, and keeps the earlier half-gate conditioned on the exact parity cylinder.

```js
const weights=(()=>{
const rows=[[1,2,1,7],[2,2,1,5]];
const D=22,G=14,H=100,PO2=Array.from({length:G+1},(_,i)=>2n**BigInt(i)),PO3=Array.from({length:G+1},(_,i)=>3n**BigInt(i));
function gate(A,B,a,b,h){
 if(a<=A&&b<B&&b>0n)return true;
 if(h===0||a*PO2[h]>A*PO3[h])return false;
 if(a%3n===0n&&b%3n===2n&&gate(A,B,2n*a/3n,(2n*b-1n)/3n,h-1))return true;
 return gate(A,B,2n*a,2n*b,h-1);
}
function v2(x){let h=0;while(x%2n===0n){x/=2n;h++}return h}
const out=[];const K=3;
for(let [m,v,pass,q0,expectedBad2,expectedLive] of rows.slice(0,2)){
 let direct=0,join=0,live=0,bad2=0;const per=Array(1<<K).fill(0);
 const M=2n**BigInt(m+1),V=2n**BigInt(v),p=3n**BigInt(m),u=3n**BigInt(Math.floor((v-2)/2)+1);
 function weight(A,B,d){
  let full=2**(D+1-d);if(!pass)return full;
  let a=u*p*(A/M)/V,b=u*(p*((B+1n)/M)-1n)/V;
  let h=v2(b+1n),e=v2(a);if(h+2>e)return full/2;
  let q=(b+1n)>>BigInt(h),r=(3n**BigInt(h)*q)%4n;
  return r===3n?0:full;
 }
 function rec(A,B,a,b,d,h,r){
  if(a<=A&&b<B){direct+=2**(D-d);return}
  if(h>0&&gate(A,B,a,b,G)){join+=2**(D-d);return}
  if(h===H||(a%2n&&d===D)){live+=2**(D-d);if(d<K)throw Error('early live');const x=weight(A,B,d);bad2+=x;per[r]+=x;return}
  if(a%2n){rec(A*2n,B,a*2n,b,d+1,h,r);rec(A*2n,B+A,a*2n,b+a,d+1,h,r+(d<K?2**d:0));return}
  if(b%2n)rec(A,B,3n*a/2n,(3n*b+1n)/2n,d,h+1,r);
  else rec(A,B,a/2n,b/2n,d,h+1,r);
 }
 let A=M*2n*V,B=M*BigInt(q0)-1n;rec(A,B,A,B,0,0,0);
 if(direct+join+live!==2**D||bad2!==[381934,576486][m-1]||live!==[191221,288748][m-1])throw Error([m,bad2,live]);out.push({m,v,per});
}

return out;
})();
const bank=((rows)=>{
const H=28,Z=65,P=Array.from({length:Z},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i)), PN=P.map(Number);
const INV=P.map(d=>{let a=[];for(let j=0,z=1n;j<Z;j++,z=z*((d+1n)/2n)%d)a.push(z);return a;});
const cache=new Map();
function bank(p,s,b){
 const key=[p,s,b].join(",");if(cache.has(key))return cache.get(key);
 let raw=[];function rec(h,k,B){
  let C=Q[s]*B-Q[h]*b;
  if(C%P[Math.min(p,k)])return;
  if(Q[h]*P[p]<Q[s]*P[k]){
   let d=k-p;if(d<=0){raw.push([0,0]);return}
   let r=(C/P[p])*INV[d][h]%P[d];if(r<0)r+=P[d];
   raw.push([d,Number(r)]);return;
  }
  if(h===H||Q[H]*P[p]>=Q[s]*P[k+H-h])return;
  rec(h+1,k,2n*B);rec(h+1,k+1,2n*B+P[k]);
 }rec(0,0,0n);cache.set(key,raw);return raw;
}
function census(list){
 const seen=P.map(()=>new Set());for(const l of list)for(const [d,r] of l)seen[d].add(r);
 const hist=[];let sum=0n,m=0;for(let d=0;d<Z;d++){const set=seen[d];for(const r of set)for(let i=0;i<d;i++)if(seen[i].has(r%PN[i])){set.delete(r);break}
 if(set.size){sum=sum*P[d-m]+BigInt(set.size);m=d;hist.push([d,set.size]);}}
 return {n:String(sum),m,hist};
}
let base=[[[1,2]],bank(0,0,0n),bank(1,1,1n),bank(2,2,5n)];
let expected=census(base);
if(expected.n!=="185959727"||expected.m!==18)throw Error(JSON.stringify(expected));

let result=[];for(const [m,v,_,q0] of rows){
 let n=Q[m+1]*BigInt(q0)-1n,A=Q[m+v+2],s=0,p=0,b=0n, add=[], sites=[];
 while(s<Z-2 && (A*P[p])%Q[s+1]===0n){
  let z=(P[p]*n+b)/Q[s], odd=z%2n===1n;
  if(odd){b=3n*b+Q[s];p++}s++;
  if(s>2&&b%3n===2n*Q[s]%3n){sites.push([s,p,String(b)]);add.push(bank(p,s,b))}
 }
 const all=census([...base,...add]);result.push({m,v,q0,all,sites});
}
return {H,base:expected,result};
})([[1,7],[2,5]].flatMap(([m,q])=>Array.from({length:8},(_,j)=>[m,5,1,q+8*j])));
let sum=0n;
for(const {m,per} of weights){
 const base=m===1?197105372n:197094851n;
 bank.result.filter(x=>x.m===m).forEach(({all},j)=>{
   sum+=BigInt(per[j])*(BigInt(all.n)*3n**BigInt(18-all.m)-base)*BigInt(3-m);
 });
}
if(sum!==169225863706n)throw Error("weighted gain");
console.log(weights,bank.result.map(({m,q0,all})=>[m,q0,all.n,all.m]),String(sum));
```
