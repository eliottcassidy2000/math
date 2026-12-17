# One lie and one erasure on a marked dyadic edge, without rereads

Extend the [one-lie marked edge result](https://github.com/eliottcassidy2000/math/blob/c534de380c256400828e5f63eb52cc6182971543/research/gilbreath-dyadic-edge-one-error-exact-no-reread.md). The [atlas distinction between classification and checking one actual assignment](https://github.com/eliottcassidy2000/abstract-structures/blob/e5cee26eef0084c9f682caf5b9ed6b9c28c598dd/abstract-concepts/monotone-hypergraph-adaptive-no-reread-law.md) matters: the job here is to classify all traces, not verify a particular certificate.

For a length-L dyadic binary edge with equal endpoint bits and cap r on ascents, the optimum against **one wrong reply and one separately flagged erasure**, with no physical XOR reread (even an erased query counts as used), is **L+2 for middle caps and L+3 for the two extreme caps**. At L=16, this is 18 or 19. As before, write n=L−1. An adversary erasing the first question reduces to the established one-lie no-reread lower bounds n+2 and n+3, so add one to each for the lower bounds.

## Middle caps: exchange the omitted toggle

The input is an even-weight toggle word of length L. Ask the first n toggles. If one coordinate is erased, ask the original omitted toggle instead. Since all L toggles XOR to zero, the new basis is again a list of all but one toggle. In this basis the erased query is physically the XOR of *all n* current coordinates; never use that checksum again. This distinguishes this repair from merely repeating the original read.

Given reported coordinates y, the unknown input is y or one neighbor, the latter having spent the lie. Write J for the set of neighbors changing the truth value. For a middle even-weight threshold, the only nonempty sensitivity sizes are n−2r or 2r+1: a pass can be crossed only by raising its boundary weight by two, and a fail by lowering it by two. In particular 3≤|J|≤n−2. Choose distinct a,b outside J.
- Query J. On agreement, all remaining candidates give the reported decision. On disagreement the one lie is spent, and J∪{a} gives the correct decision because it agrees with J on remaining neighbors.
- If J is erased, use J∪{a} as the first check. Agreement is enough; on disagreement use J∪{b}, whose restriction to J∪{a} is J.
- If J∪{a} is erased after a disagreement, use J∪{b} instead.

Every check is a nonunit proper subset in the current basis. Thus none repeats the erased original coordinate (now the all-coordinate mask) or any initial read. With an early erasure use at most (n+1)+2; with a late erasure use at most n+3.

## Extreme caps: keep the full checksum fresh

Each extreme is equality to one distinguished word, or its complement. At n=3 a length-seven simplex code deals with the two faults without feedback. Otherwise n≥7. If an initial coordinate i is erased, query i XOR j with any other j. The new erased mask has size two rather than n, so the all-coordinate checksum is still available. In this new coordinate basis, sensitivities of an equality test are empty, singleton, or full. Empty needs no check; singleton J can use three distinct masks J plus one different outside coordinate per mask, skipping prior masks. The first agreement settles the answer; after a disagreement one fresh mask settles it, with a spare in case of erasure.

For the full star, first query all coordinates. In the descriptions below, agreement and disagreement are with the corresponding reported parity.
- If the full checksum disagrees, the lie is spent. Split it into fresh masks A and B of sizes two and n−2. If A disagrees, y is ruled out. If A agrees, only y and B-neighbors remain; query B, or if erased, query B plus any bit of A. If A itself is erased, use a fresh split into two more masks and XOR their answers.
- If the full checksum is erased, ask A and B. Both agreeing leaves only y. At the first disagreement the lie is spent and the remaining candidates are y and neighbors inside the disagreeing part. Query that part plus any bit of the other part. This is fresh and answers the decision. The erased full mask cannot be this query since the other part has at least two bits.

There is always a fresh split: varying a two-element part avoids the erased pair from the original basis, or the one erased partial check, while the complementary part has size at least five. This costs at most n+4 with the erasure; the reference one-lie cases on either side of it do not need more.

## Replay

All fault placements are checked on every input at lengths 4 and 8 and a reproducible sample of 64 at length 16 (including both extreme words), for 264,080 cases. This classifies a *single* marked edge, not optimal paths or the infinite prime wall.

```js
const replay=()=>{
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const p=x=>wt(x)&1;
function solve(n,cap,x,lie,erase){
 const all=(1<<n)-1;
 const extreme=cap===0||cap===(n-1)/2;
 const test=x=>+(wt(x)+p(x)<=2*cap);
 if(n===3){let S=[1,2,3,4,5,6,7],A=S.map((v,j)=>j===erase?2:p(v&x)^+(j===lie));
  for(let y=0;y<8;y++)if(S.filter((v,j)=>A[j]<2&&A[j]!==p(y&v)).length<=1)return [test(y),7];
  throw Error("code");}
 let basis=Array.from({length:n},(_,i)=>1<<i),seen=new Set(),calls=0,Y=0,jLost=-1;
 function q(v){if(!v||seen.has(v))throw Error(["repeated",n,cap,v,[...seen]]);seen.add(v);let c=calls++;return c===erase?2:p(v&x)^+(c===lie);}
 for(let i=0;i<n;i++){let b=q(1<<i);if(b===2)jLost=i;else Y|=b<<i;}
 if(jLost>=0){
  const jj=1<<jLost, other=jj===1?2:1;
  basis[jLost]=extreme?jj|other:all;
  Y|=q(basis[jLost])<<jLost;
 }
 function physical(m){let t=0;for(let i=0;i<n;i++)if(m>>i&1)t^=basis[i];return t}
 function val(y){if(jLost<0)return y;let v=y^(y&(1<<jLost)),missing=(y>>jLost&1)^p(v&basis[jLost]);return test(v|(missing<<jLost));}
 const f=jLost<0?test:val;
 function Q(m){const r=q(physical(m));return r===2?2:r^p(Y&m);}
 let J=0;for(let i=0;i<n;i++)if(f(Y)!==f(Y^(1<<i)))J|=1<<i;
 if(!J)return [f(Y),calls];
 if(J!==all){
   if(wt(J)===1){
     let fresh=Array.from({length:n},(_,i)=>1<<i).filter(v=> !(v&J) && !seen.has(physical(J|v)));
     const a=J|fresh[0],b=J|fresh[1],c=J|fresh[2];
     let r=Q(a);
     if(r===2){r=Q(b);return [f(Y)^(r?Q(c):0),calls];}
     if(!r)return [f(Y),calls];
     let s=Q(b);if(s===2)s=Q(c);return [f(Y)^s,calls];
   }
   if(wt(J)<3||wt(J)>n-2)throw Error(["middle sensitivity",J,n,cap,Y]);
   let a=(all^J)&-(all^J),b=(all^J^a)&-(all^J^a);
   let r=Q(J);
   if(r===2){r=Q(J|a);if(!r)return [f(Y),calls];let z=Q(J|b);return [f(Y)^z,calls]}
   if(!r)return [f(Y),calls];let z=Q(J|a); if(z===2)z=Q(J|b);return [f(Y)^z,calls];
 }
 const pick=excluded=>{for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=(1<<i)|(1<<j),b=all^a;if(!excluded.has(physical(a))&&!excluded.has(physical(b)))return [a,b]}throw Error("split");};
 let r=Q(all);
 if(r===2){
   let [a,b]=pick(seen);
   if(Q(a)){let c=(all^a)&-(all^a);return [f(Y)^Q(a|c),calls];}
   if(Q(b)){let c=a&-a;return [f(Y)^Q(b|c),calls];}
   return [f(Y),calls];
 }
 if(!r)return [f(Y),calls];
 let [a,b]=pick(seen);
 let z=Q(a);
 if(z===2){let [u,v]=pick(seen);return [f(Y)^Q(u)^Q(v),calls];}
 if(z)return [f(Y)^1,calls];
 let w=Q(b);
 if(w===2){let c=a&-a;w=Q(b|c);}
 return [f(Y)^w,calls];
}
let total=0,maxima={};
for(let n of [3,7,15]){
 const M=n===15?64:2**n;
 for(let cap=0;cap<=(n-1)/2;cap++){
 let hi=0;for(let k=0;k<M;k++){
 const x=n===15?(k===1?32767:((k*31847)&32767)):k;
 for(let l=-1;l<n+4;l++)for(let e=-1;e<n+4;e++)if(l!==e||l===-1){
  let [v,c]=solve(n,cap,x,l,e),want=+(wt(x)+p(x)<=2*cap);
  if(v!==want)throw Error(["wrong",n,cap,x,l,e,v,c,want]);
  hi=Math.max(hi,c);total++;
 }
 }
 if(hi!==n+3+(cap===0||cap===(n-1)/2))throw Error(['optimum',n,cap,hi]);
 maxima[n+","+cap]=hi;
 }}
 return {total,maxima};
};
const result=replay();
if(result.total!==264080)throw Error("replay count");
console.log(result);
```
