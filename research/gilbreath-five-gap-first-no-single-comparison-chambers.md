# First five-gap chambers where no single comparison finishes the read

The [four-gap twin classification](https://github.com/eliottcassidy2000/math/blob/031e4e17b96703315e6a7dfeff0e868e9bd6525d/research/gilbreath-four-gap-sign-twins-exact-and-mod10-span84.md) identifies one endpoint comparison that distinguishes the twins. At five gaps that fails. There are two natural meanings of “first actual”: a chart that occurs, with all its bag-compatible permutations admitted as alternatives, and a chamber whose comparison obstruction is witnessed entirely by consecutive-prime charts that have already occurred. This note certifies both finite cutoffs separately.

The sign word is read row by row, left to right, from right parent minus left parent, retaining zeros. Signs on all four fold rows and the unordered gap multiset are supplied. A comparison may inspect any one of the ten unordered pairs of raw positions and return the three-way sign. It fixes the apex exactly when the apex is constant on each of that comparison's answer classes.

## First occurred chart, arbitrary permutations within its chamber

The first chart in the increasing prime list whose bag and sign word leave no sufficient one-pair comparison starts at **4813**:
```
primes  4813,4817,4831,4861,4871,4877
gaps    4,14,30,10,6
sign    ++-- / ++- / -+ / +
```
The flat string is `++--++--++`. Its complete bag-compatible chamber consists of
```
(4,14,30,10,6)  -> 10
(6,14,30,10,4)  ->  6
(10,14,30,6,4)  -> 10
```
Only the comparisons of positions 1 with 5 and 1 with 4 (positions numbered from one) vary across these three words. The middle word agrees with the first on the latter comparison and with the last on the former. Two comparisons suffice, and a fold on this sign word has apex −g₁+2g₂−2g₄+g₅. No claim here that both synthetic alternatives occur at this same prime scale.

## First obstruction using only actually observed charts

If one admits only arrangements already seen in the prime list, the first completed obstruction occurs upon reaching **347239**. Here every listed word is a genuine consecutive-prime gap chart:
```
first prime       gaps                  apex
14243             6, 2,30,12,10           8
301933           10, 6,30,12, 2          12
347239           12, 6,30,10, 2           6
```
The common bag is {2,6,10,12,30}, and the flat sign word is `-+--+---+-`. The three different apexes themselves force a failure of every single comparison, since all raw gaps are distinct and every comparison has only two answers. The comparisons (1,4) and (2,5) distinguish all three. The corresponding apex formula is −g₁+2g₄−g₅. In particular one signed integer read is not subject to the two-answer obstruction; the exact question here prices raw pair comparisons.

## Replay of both firsts

Sieve the entire prime interval up through the right endpoint of the second witness, then scan all six-prime windows in increasing start order. Testing all 120 permutations once per encountered bag would suffice for the first assertion; the code only does this until its first failure. For the stronger observed version it stores the actually occurred orientations keyed by bag **and** full sign word, and checks the first moment at which no comparison works.
```js
const L=347299,C=new Uint8Array(L+1),pr=[];
for(let p=2;p<=L;p++)if(!C[p]){
  pr.push(p);if(p*p<=L)for(let q=p*p;q<=L;q+=p)C[q]=1;
}
const idx=[0,1,2,3,4], P=[],pairs=[];
function perm(a,b){if(!b.length){P.push(a);return;}
  b.forEach((x,i)=>perm([...a,x],b.filter((_,j)=>i!==j)));
}
perm([],idx);
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
function fold(g){let s="";
  while(g.length>1)g=g.slice(1).map((x,i)=>{
    const d=x-g[i];s+=d>0?"+":d<0?"-":"0";return Math.abs(d);
  });
  return [s,g[0]];
}
function obstruct(W){
  if(W.length<3)return false;
  return pairs.every(([i,j])=>{
    const seen=new Map();
    for(const {g,h} of W){
      const k=Math.sign(g[i]-g[j]);
      if(seen.has(k)&&seen.get(k)!==h)return true;
      seen.set(k,h);
    }
    return false;
  });
}
let possible=null,seen=null,B=new Map();
for(let i=0;i+5<pr.length;i++){
  const p=pr.slice(i,i+6), g=p.slice(1).map((x,j)=>x-p[j]);
  const b=g.slice().sort((x,y)=>x-y), [s,h]=fold(g);
  if(!possible){
    let W=new Map();
    for(const u of P){let w=u.map(j=>b[j]);const [t,v]=fold(w);
      if(t===s)W.set(w.join(),{g:w,h:v});
    }
    if(obstruct([...W.values()]))possible={p,W:[...W.values()]};
  }
  if(!seen){
    let k=b.join()+"/"+s;
    if(!B.has(k))B.set(k,new Map());
    let W=B.get(k);
    if(!W.has(g.join()))W.set(g.join(),{g,h,p:p[0]});
    if(obstruct([...W.values()]))seen={p,W:[...W.values()]};
  }
  if(possible&&seen)break;
}
if(possible?.p[0]!==4813||seen?.p[0]!==347239||seen.W.map(x=>x.p).join()!=="14243,301933,347239")
 throw Error(JSON.stringify({possible,seen}));
```

This is about the complete sign comparison model on finite actual prime windows, not Gilbreath's full conjecture or the prevalence of the obstruction. Archive draws for the bundled pass are the [four-gap twin classification](https://github.com/eliottcassidy2000/math/commit/031e4e17b96703315e6a7dfeff0e868e9bd6525d), [permutation-cover gap transport](https://github.com/eliottcassidy2000/math/commit/6f8fbad06e5fa205d0ea89fe041c6762876c4507), and [typed Zeckendorf rank selection](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc): a compressed bag can preserve its entries yet forget their positional assignment.

## The odd-modulus checksum crosses this real seam

The **same** paired checksum, (g₁+g₂)/2 modulo 3, recovers the apex in both specified three-word decision sets. On the first complete synthetic chamber its outputs in displayed order are 0,1,0, matching the two apex classes exactly. On the three genuinely observed charts its outputs are 1,2,0, distinguishing the three apexes. A single raw comparison cannot do either job, while one rounded/modular report on the ordered pair can. This is an exact instance of the additive-report versus raw-comparison distinction, not an odd-modulus law for arbitrary chambers.
