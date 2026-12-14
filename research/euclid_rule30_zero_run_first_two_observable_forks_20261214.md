# Rule 30's first two recurrent forks are visible in zero-run forecasts

For the fair-input speed-one characteristic, condition on n no-flips. For k≤36,288 and n≥16(2k−1), let S_k count the possible next k flip words (not their weights), and W_k count just those starting with 1. Using [Shannon's exact trimming law](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2), [Kantor's first forecast certificate](https://github.com/eliottcassidy2000/math/commit/e4dd79fd0c0ab33212a357305e0906c6648b541f), and [Rowland's periodic-column recursion, §5](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf), the exact affine stretches are:

```
  210 ≤ k ≤ 26,604   W=32   S=32k−3376        (inherited)
26616 ≤ k ≤ 29,143   W=64   S=64k−854742
29149 ≤ k ≤ 36,288   W=96   S=96k−1787362
```

The intermediate jumps (otherwise W stays constant) are:
```
k       26605 26606 26608 26610 26616 | 29144 29146 29148 29149
W_k        48    58    62    63    64 |    80    91    94    96
```
S_26605=848000; S_36288=1696286. The first fork is visible at the earliest possible read by light-cone width, even though only half of its new candidate readings are distinct then. These increases happen without any increase in temporal period.

**State and observation proof.** Write U(x)_j=x_j XOR (x_(j+1) OR x_(j+2)). The conditioning leaves G^n(z) with z fair and G(z)=U(00z). Under G, leading zeros and the position of the first 1 are invariant. Retain all columns after that first 1. From the latest two periodic columns a,b, the next column obeys x_(t+1)=a_t XOR (b_t OR x_t). If b ever hits 1, a full cycle forces the new phase. Otherwise an odd net flip doubles the period and yields one orbit; an even net flip gives two different orbits. In the latter case the old full prefix has least period P, so its two differently extended phases cannot become translates while agreeing on the old prefix. A prefix whose old columns have settled requires at most their period more time to settle its next column, giving the uniform 16(2k−1) bound. Each recurrent phase can be obtained by choosing a periodic n-step predecessor as the original finite prefix, which has positive fair density.

The branch bank below finds true forks at widths 53,209, 58,288 and 72,577. The first period-32 state is at width 87,868, in branch 01 with this phase convention. Only the state bank, not the word projection, is asserted through width 87,868. All recurrent prefixes extend to a longer recurrent prefix because the next column always has a periodic continuation, possibly after doubling. A word starting with 1 comes from first 1 at tail location 0 or 1. Deduplicate the projections of every state and both placements; the cutoff 58,400 leaves 96 candidate words. Sorting by lexicographic order and recording the adjacent common-prefix lengths computes every W_h through 29,200. The bound W≤96 then extends the saturated value through 36,288, since 2k still misses the next fork. Grouping by the first flip time, leading zeros can be trimmed (each step applies G to the remaining tail, permuting recurrent phases); hence S_k=1+Σ_(h=1)^k W_h.

The [archived square-sum prefix audit](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/00-navigation/S124.md) motivated treating a word projection separately from its prefix-decodable producer. It is not a proof dependency. No claim concerns the fixed-seed center, physical primes, or hidden-state ranks.

**Exact replay**
```js

function branches(end){
 let bank=[{a:[0],b:[1],cols:[[1]],h:""}],events=[];
 for(let i=1;i<end;i++){
  const next=[];
  for(const q of bank){
   const {a,b}=q,P=b.length,live=b.some(Boolean);
   let x=0;
   if(live)for(let j=0;j<P;j++)x=a[j]^(b[j]|x);
   const c=[];for(let j=0;j<P;j++){c.push(x);x=a[j]^(b[j]|x);}
   if(x!==c[0]){
    events.push([i+1,q.h,P,2*P]);const d=c.concat(c.map(z=>z^1));
    q.cols.push(d);next.push({a:b.concat(b),b:d,cols:q.cols,h:q.h});
   }else if(!live){
    events.push([i+1,q.h,P,P]);
    const d=c.map(z=>z^1);
    next.push({a:b,b:c,cols:q.cols.concat([c]),h:q.h+"0"},{a:b,b:d,cols:q.cols.concat([d]),h:q.h+"1"});
   }else{q.cols.push(c);next.push({a:b,b:c,cols:q.cols,h:q.h});}
  }
  bank=next;
 }
 return {bank,events};
}
function test(k){
const {bank,events}=branches(2*k),list=[];
for(const q of bank)for(let j=0;j<q.b.length;j++){
 let a="",b="";
 for(let i=2*k-1;i>=0;i--) { const c=q.cols[i];a+=c[j%c.length]; }
 let z=BigInt("0b"+a),mask=(1n<<BigInt(2*k))-1n;
 for(let r=0;r<=1;r++){
  let x=(z<<BigInt(r))&mask,word="";
  for(let t=0;t<k;t++){word+=((x&3n)!==0n?"1":"0");x^=(x>>1n)|(x>>2n);}
  list.push(word);
 }
}
list.sort();const C=new Uint16Array(k+1);C[1]=1;for(let i=1;i<list.length;i++){
 let j=0;while(j<k&&list[i-1][j]===list[i][j])j++;
 if(j<k)C[j+1]++;
}
let eventsW=[],W=0,S=1;for(let j=1;j<=k;j++){if(C[j])eventsW.push([j,W+=C[j]]);S+=W}
return {k,events,eventsW,S,W};
}
const small=test(210), c=test(29200), a=branches(87868);
if(small.S!==3344||small.W!==32||c.S!==1015838||c.W!==96)throw Error("support");
if(JSON.stringify(c.eventsW.filter(([h])=>h>=26605))!=="[[26605,48],[26606,58],[26608,62],[26610,63],[26616,64],[29144,80],[29146,91],[29148,94],[29149,96]]")throw Error("branches");
if(JSON.stringify(a.events.slice(4))!=='[[53209,"",16,16],[58288,"0",16,16],[72577,"1",16,16],[87868,"01",16,32]]')throw Error("phase wall");
```
