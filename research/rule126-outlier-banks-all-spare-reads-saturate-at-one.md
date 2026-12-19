# One spare depth saturates the Rule 126 weighted outlier envelope

In the limiting one-sided weighted model, for every fixed e≥1 and any finite bank of at least 2e+4 distinct nonnegative depth offsets, **additional reads beyond the first spare cannot improve the leading worst-case error constant**. Moreover all optimal larger banks are exactly the supersets of one of the six [one-spare optima](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md). This is a minimax envelope statement, not an assertion about realized errors in the public automaton.

Write r=ρ/θ, bracketed by 1.63203 and 1.63205 in the source. For offsets i<j<k let G be the weighted Lagrange norm
```
G(i,j,k)=r^i/((j−i)(k−i))+r^j/((j−i)(k−j))+r^k/((k−i)(k−j)).
```
The bank's cost is the maximum, over removal of 2e reads, of the minimum G of any surviving triple. Equivalently, the hypergraph of triples at a tested cost must have vertex-cover number past 2e.

## Why no extra reads lower the cost

An adversary can remove the 2e deepest reads, leaving offsets at least 2e. The unrestricted optimum among triples with offsets at least zero is uniquely (0,1,6), with translation multiplying G by r^offset. Hence every bank has cost at least C_e=r^(2e)G(0,1,6). The one-spare optimum already attains C_e. Appending arbitrary offsets does not hurt that attainment.

## Why every optimum contains an old minimal bank

For e=1, any triple with largest offset k≥13 has G≥r^k/k²>C_1 (the lower bound increases from k=13). Thus arbitrary additional offsets above 12 cannot help one meet C_1; there are exactly 51 candidate triples at or below the threshold. Delete any two vertices and demand a surviving triple. The exact 13-vertex check below says this is possible precisely when the retained bank contains {0,1,2,3} plus one of {5,8},{6,8},{7,8},{8,9},{8,10},{8,11}. Testing vertex pairs in the whole universe is equivalent to testing pairs in the bank; deletions outside the bank only make the adversary weaker.

For general e>1 an optimum must contain all offsets 0,…,2e. If any is missing, deleting the 2e deepest reads leaves every surviving offset at least 2e+1, with strictly worse lower bound. In particular 0 and 1 are present. Delete them, then shift all remaining offsets down by two. The resulting bank has cost at most C_e/r²=C_(e−1) against e−1 outliers, because every deletion of 2e−2 reads in the tail can be combined with deletion of 0 and 1. By induction it contains a minimal one-spare optimum for e−1; put back 0 and 1 to find a minimal one-spare optimum for e. The converse follows by monotonicity.

## Reproducible exact finite certificate

Every quantity is compared over the same certified interval for r; only the named triple can tie the threshold. The cutoff k≥13 also proves unrestricted minimization of G(0,1,6) reduces to k≤12. Indeed it already excludes such k at the larger threshold C_1, and translation strictly increases the cost.

```js
const B=100000n,L=163203n,U=163205n;
function cost(i,j,k,r){
 i=BigInt(i);j=BigInt(j);k=BigInt(k);
 const a=j-i,b=k-j,c=k-i;
 return [b*r**i*B**(k-i)+c*r**j*B**(k-j)+a*r**k,a*b*c*B**k];
}
const gt=([a,b],[c,d])=>a*d>b*c;
const capL=cost(2,3,8,L),capU=cost(2,3,8,U);
if(!gt([L**13n,169n*B**13n],capU))throw Error("tail");
const E=[];
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)for(let k=j+1;k<13;k++){
 let lo=cost(i,j,k,L),hi=cost(i,j,k,U),key=[i,j,k].join();
 if(key==="2,3,8"||gt(capL,hi)) E.push((1<<i)|(1<<j)|(1<<k));
 else if(!gt(lo,capU))throw Error("uncertain "+key);
 if(i===0&&key!=="0,1,6"&&!gt(lo,cost(0,1,6,U)))throw Error("triple optimum");
}
if(E.length!==51)throw Error("edges");
const known=[[5,8],[6,8],[7,8],[8,9],[8,10],[8,11]].map(([a,b])=>15|(1<<a)|(1<<b));
for(let x=0;x<(1<<13);x++){
 const ok=E.filter(f=>(x&f)===f);
 let survives=true;
 for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)
  if(!ok.some(f=>!(f&((1<<i)|(1<<j)))))survives=false;
 if(survives!==known.some(f=>(x&f)===f))throw Error("bank "+x);
}
```
