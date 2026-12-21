# One erased physical anchor: exact site/modulus frontier

Extend [Weil's 18-site optimum](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) in the same hundred-panel wheel and fixed physical-site model. At most one site is erased, and each site's composite residue is erased in its entirety.

| Number of available physical sites | Least possible largest modulus |
|---|---:|
| 17 or fewer | impossible |
| 18 | 244001 (Weil) |
| 19 | 1389 |
| 20 or more | 463 |

Keep Weil's two anchors in each of the eight disjoint exceptional panels; their moduli are at most 59. The overlap of panels 435817 and 435859 is the only other component. In that component use these banks, in (site, modulus) notation:

    three sites: (435679,799), (435733,527), (435763,1389)
    four sites:  (435679,31),  (435733,17),  (435731,463), (435763,141)

The three products are 17·47, 17·31 and 3·463. Every one of the 146 bad tapes in the overlap is rejected by at least two distinct sites in both banks. The 19-site saving factors the expensive shared spare over different named anchors instead of demanding that either anchor do the entire job.

## Upper bounds and exhaustive 19-site lower bound

Use the exact tape offsets G from Weil's replay, stopping just before its line `const groups=G.map` and returning G. In the overlap, label the bad tapes by their panel and by their position in its list. At a site x inside the panel, anchor a candidate c at its named index i. A prime q rejects the candidate exactly when q divides one of x+c[t]−c[i]. All these numbers are larger than the moduli under consideration. Thus a composite modulus rejects the union of the prime masks for its divisors, and repeated factors or a factor 2 add nothing. A site outside a panel rejects no candidate of that panel.

With at most 19 sites and a cap below 244001, we must use three sites in the overlap (two is ruled out by Weil), because each isolated region needs at least two. Let U be the entire bad tape set and A,B,C the three rejection masks. Double coverage is exactly the condition that all three pairwise unions equal U. For each site, drop any mask contained in a mask at the same site of smaller modulus; this preserves existence even under distinct-site constraints. The complete scan through 1389 has no triple below that value. A direct replay follows.

```js
const P=G.filter(g=>g.p===435817||g.p===435859);
const X=[...new Set(P.flatMap(g=>g.S))], cap=1389;
const spf=new Uint32Array(500000);
for(let i=2;i<spf.length;i++)if(!spf[i])
 for(let j=i;j<spf.length;j+=i)if(!spf[j])spf[j]=i;
const cat=[], tables=new Map();
for(const x of X){
 const V=new Map();let k=0n;
 for(const {S,C} of P){
  const i=S.indexOf(x);
  for(const c of C){
   if(i>=0)for(const t of c){
    for(let y=x+t-c[i];y>1;){
     const p=spf[y];if(!p)throw Error("factor range");
     if(p>2&&p<=cap)V.set(p,(V.get(p)??0n)|(1n<<k));
     while(y%p===0)y/=p;
    }
   }
   k++;
  }
 }
 if(k!==146n)throw Error("wrong census");
 const R=Array(cap+1).fill(0n),keep=[];
 for(let m=3;m<=cap;m+=2){
  let p=spf[m],b=R[m]=R[m/p]|(V.get(p)??0n);
  if(b&&!keep.some(a=>(a&b)===b)){keep.push(b);cat.push({x,m,b});}
 }
 tables.set(x,R);
}
const U=(1n<<146n)-1n;
let C=cat.filter(t=>t.m<1389);
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 const a=C[i],b=C[j];
 if(a.x===b.x||(a.b|b.b)!==U)continue;
 let need=U^(a.b&b.b);
 for(let k=0;k<j;k++){
  const c=C[k];
  if(c.x!==a.x&&c.x!==b.x&&(c.b&need)===need)throw Error("smaller triple");
 }
}
for(const bank of [
 [[435679,799],[435733,527],[435763,1389]],
 [[435679,31],[435733,17],[435731,463],[435763,141]]
]){
 let once=0n,twice=0n;
 for(const [x,m] of bank){const b=tables.get(x)[m];twice|=once&b;once|=b;}
 if(twice!==U)throw Error("bad bank");
}
```

## Global modulus floor, even with arbitrarily many locations

The bad tape in the panel 435817 having half-gaps

    2,3,1,3,3,5,13,2,7,2,3,1,2,4,11,13,11,1,3,6,6,3,5,19

can be rejected below modulus 463 only at **435679**. This may be checked directly by constructing its offsets and factoring its translated entries at each panel site. There is also a counterpart in panel 435859. Either one suffices: erase the unique useful site and the bad tape survives every other report, regardless of how many are supplied. This proves the absolute floor, and the four-site overlap bank attains it with 20 total. For an exact arithmetic check with the above fixture:

```js
const w=[2,3,1,3,3,5,13,2,7,2,3,1,2,4,11,13,11,1,3,6,6,3,5,19];
let off=[0];for(const d of w)off.push(off.at(-1)+2*d);
const g=P.find(g=>g.p===435817),j=g.C.findIndex(c=>String(c)===String(off));
if(j<0)throw Error("missing rival");
const b=1n<<BigInt(j);
const hit=g.S.filter(x=>tables.get(x).slice(1,463).some(a=>a&b));
if(String(hit)!=="435679")throw Error("not a unique site");
```

The cost distinction echoes [frieze precision-cycle gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md), [Petersen marked ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md), and [Brier disjoint protection masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier-erasure-mask-feedback-packing.md): symmetry of a combined read does not entitle it to protection at two physical sites. This is an exact finite tradeoff, not a prime adjacency theorem.
