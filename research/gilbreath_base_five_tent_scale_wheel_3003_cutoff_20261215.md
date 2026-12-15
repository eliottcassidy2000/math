# Wheel 3003 rules out powers of five from q=72

The [231-wheel obstruction](https://github.com/eliottcassidy2000/math/commit/5fd0e0a39e218c4e8f2295aad44a65b3ee2a2b19) excludes scale powers of five for q>=140. By including 13, the **last complete unit-scale walk is at q=71**. Thus for any prime parameter q>=73, a sharp tent whose scale is a prime power and whose first label exceeds 13 can only have base 3. There is no claim that base 3 is realized. This applies to nonconsecutive as well as consecutive prime packets.

## One rising sweep certifies all full palindromes

With scale a unit modulo P, divide the labels and half-gaps by s. Write state (v,t) for current normalized half-gap and the label **after** that gap. Initially the two same-height gaps give state (v,a+4v), provided a,a+2v,a+4v are all units. The rising move of size h takes v to v±h and adds twice the new height to the label. Past translations and entrances can be merged at identical states because no future rule depends on them. Let F_q be the frontier after moves 1,...,q.

There are 2q+3 half-gaps. The forward scan consumes the first q+2 gaps. A reverse scan (negate the labels to retain positive increments, but do not negate half-gaps) consumes the last q+2 gaps. The two scans both consume **the same central gap**. Thus if forward ends at (v,t), reverse must end at (v,2v−t), since its final label is the negative of the label just before that shared gap. This is both necessary and sufficient for gluing the two words with one overlap. In particular, a check that compares distinct heights v±q would be at the wrong seam. One rising sweep with a reflected lookup per frontier finds all widths, and when the rising frontier becomes empty it stays empty.

For P=3003=3·7·11·13, there are 538 rising terminal states at q=71, exactly four of which pass the overlap lookup. No q from 72 to 96 passes. At q=97 the rising frontier itself is empty. The q=71 statement is a modular existence certificate: any finite sign word reached by the two frontiers can be given positive half-gaps by lifting its initial half-gap by a sufficiently large multiple of P.

Combining wheels 105, 165 and 3003 already shows that for q>=72 every scale of such a prime tuple is divisible by one of 3, 35, 55, 65, 77. This is a hitting-set statement on the three wheel supports, not sufficiency. The 195-wheel supplies an additional constraint at larger q as in the preceding result.

```js
function check(P, ps, max) {
  const g = new Uint8Array(P);
  for(let t=0;t<P;t++) g[t]=+ps.every(p=>t%p!==0);
  const seen=new Uint16Array(P*P); let S=[];
  for(let v=0;v<P;v++) for(let t=0;t<P;t++) {
    if(g[t]&&g[(t+2*v)%P]&&g[(t+4*v)%P]) {
      const k=v*P+(t+4*v)%P;
      seen[k]=1; S.push(k);
    }
  }
  const out=[];
  for(let q=1;q<=max && S.length;q++){
    const h=q%P, next=[], stamp=q+1;
    for(const k of S){
      const v=(k/P)|0, t=k%P;
      for(const a of [(v+h)%P,(v+P-h)%P]){
        const x=(t+2*a)%P, j=a*P+x;
        if(g[x]&&seen[j]!==stamp){seen[j]=stamp;next.push(j);}
      }
    }
    let joined=0;
    for(const k of next){
      const v=(k/P)|0, t=k%P, z=((2*v-t)%P+P)%P;
      if(seen[v*P+z]===stamp) joined++;
    }
    out.push([q,next.length,joined]); S=next;
  }
  return out;
}
for(const [P,ps,last,finish] of [
  [105,[3,5,7],31,37], [165,[3,5,11],50,52],
  [3003,[3,7,11,13],71,97],
]){
  const z=check(P,ps,finish);
  if(z.at(-1)[1] || z.at(-1)[0]!==finish ||
     z.filter(x=>x[2]).at(-1)[0]!==last) throw Error(P);
  if(P===3003 && String(z[70])!=="71,538,4")throw Error("overlap");
}
```
