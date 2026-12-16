# The first four Fano discrepancy order statistics have universal placements, but the fifth does not

Extend the [universal first-triple placement](https://github.com/eliottcassidy2000/math/blob/5434edbda55502ca7a22cee5d8098b77a0907191/research/rh-witt-fano-arbitrary-spacings-universal-placement.md). List all 14 directed triangles of the seven-point Fano chart, weight each by its three tap degrees, and sort with multiplicity. The objective at order k is to maximize its **k-th** smallest weight. This is an individual objective for each k: a placement need not be optimal at other k. It measures the cutoff before k named discrepancies enter, not a claim that the first k−1 discrepancies can be removed without modifying the chart.

For k=2,3,4 there are respectively **126, 84, 42** universally optimal labeled placements, independent of the sorted weights. A representative in each row gives the exact optimum as the k-th smallest sum of the indicated three-index terms:
```
k   degrees' ranks at Fano points 1…7     retained index triples
2   1,2,3,6,4,5,7                         123 127 136 145 235
3   1,2,3,7,4,6,5                         123 125 137 146 236 245
4   1,2,3,5,6,7,4                         123 124 135 147 156 237 246 345
```
No placement simultaneously optimizes the first and second statistic even at degrees 1,…,7: their maxima are 9 and 10, attained by disjoint sets. At k=5 there is **no universal placement**. Weights (1,11,12,13,14,15,16) and (1,2,3,17,18,19,20) have fifth-statistic maxima 31 and 38, with respectively 504 and 126 maximizers and empty intersection.

**Finite order certificate that works for arbitrary real sorted weights.** To prove that A's k-th statistic is at least B's, take any k distinct triangle ranks of A; its largest weight bounds above the weight of every triangle of B coordinatewise below any one of those selected ranks. If at least k distinct triangles of B meet that condition for every choice, B's k-th weight is always at most A's. In particular one may choose A's actual first k triangles, so ties cause no problem. For the smaller formula in the table, drop any triple with at least k other triples coordinatewise below it; tie-break by lexicographic ranks so a strict coordinatewise predecessor always comes first among equal-weight triples. Such a drop cannot change the k-th statistic. The certificate accepts every maximizer of the equally spaced tuple for k=2,3,4; a universal optimizer has to maximize that tuple, so the counts are exact.

```javascript
const forms=[1,3,6,7,4,5,2], parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const arc=(i,j)=>parity((j+1)&forms[i]), T=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
 if(arc(i,j)===arc(j,k)&&arc(j,k)===arc(k,i))T.push([i,j,k]);
function* perm(a){if(!a.length){yield [];return;}
 for(const i of a)for(const t of perm(a.filter(j=>j!==i)))yield [i,...t];}
const U=new Map();
for(const p of perm([1,2,3,4,5,6,7])){
 const t=T.map(z=>z.map(i=>p[i]).sort((a,b)=>a-b)).sort();
 const key=t.map(x=>x.join('')).join(',');
 if(U.has(key))U.get(key).n++;else U.set(key,{t,p,n:1,key});
}
const Q=[...U.values()],dom=(a,b)=>a.every((u,i)=>u<=b[i]);
function* choose(a,k,j=0){if(!k){yield [];return;}
 for(let i=j;i<=a.length-k;i++)for(const x of choose(a,k-1,i+1))yield [a[i],...x];}
function opt(k,w){
 const score=x=>x.t.map(z=>z.reduce((s,i)=>s+w[i-1],0)).sort((a,b)=>a-b)[k-1];
 const m=Math.max(...Q.map(score));return [m,Q.filter(x=>score(x)===m)];
}
const base=[1,2,3,4,5,6,7], count=a=>a.reduce((s,x)=>s+x.n,0);
for(let k=2;k<=4;k++){
 const [,q]=opt(k,base);
 for(const A of q)for(const B of Q)for(const z of choose(A.t,k))
  if(B.t.filter(v=>z.some(t=>dom(v,t))).length<k)throw Error([k,A.p,B.p,z]);
 console.log(k,count(q));
}
function common(a,b){return a.filter(z=>b.includes(z));}
console.log(common(opt(1,base)[1],opt(2,base)[1]).length);
const [a,x]=opt(5,[1,11,12,13,14,15,16]);
const [b,y]=opt(5,[1,2,3,17,18,19,20]);
console.log(a,count(x),b,count(y),common(x,y).length);
```

Archive moves: [Erdős #600's marked witness prism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/candidate-conflicts-prism-and-lost-witness-marks.md) distinguishes counting a witness from retaining its identity; here the k witnesses in the competitor must be distinct. [Crown joint budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggest testing a common bank instead of optimizing each deadline and assuming one placement attains them all. The [named-rail atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) gives the same distinction on the Gilbreath side: two tapes that agree up to one chosen guard need not have the same next failing guard. This is a finite Fano chart result, not a Gilbreath or RH estimate.
