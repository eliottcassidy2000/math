# Cap-three Gilbreath rows: an all-depth Fibonacci hierarchy

The [alternating-parity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/0128aeafa24d5032c9ba5d064a26a56f0763f5ae/abstract-concepts/gilbreath-alternating-parity-wall-zeckendorf-bijection.md) says that an alternating-parity row is safe exactly when it starts at 0 or 1 and all adjacent differences are 1. Here we count safe capped rows whose r-th fold alternates, instead of demanding alternation at the input.

Let a be a word in {0,1,2,3} of length n≥r+1 and D be adjacent absolute difference. Require the left boundary to stay ≤1 through depth r, and D^(r+1)a to be the all-ones row (the empty condition at n=r+1). By the alternating theorem this is precisely safety with an alternating row at depth r; from the all-ones row onward everything vanishes. For n≥r+2 distinct r give disjoint certificates, since an all-ones row becomes all-zero.

For **every depth r and every length**, the count satisfies the (r+2)-step Fibonacci recurrence, using the first r+2 counts starting at n=r+1. At r=0 it starts 2,3,5,8,…; at r=1, 5,9,17,31,57,…; at r=2, 16,31,61,117,225,…. We now prove the depth-uniform quotient; the earlier finite scan through r=8 is retained as an independent audit.

## Right-edge transfer and certificate

Store the rightmost entry at each depth 0,...,r in a vector x. When a symbol y0 is appended, use y_(i+1)=|y_i−x_i| through i=r. Keep exactly the transitions with y_(r+1)=1. The starting states come from all length-(r+1) words with the stated left-boundary test, with multiplicity. No retained state can hide a boundary violation: the left boundary through depth r is already fixed; later entries at depth r+1 are tested one at a time.

**Uniform coordinate.** Class 0 means the stored column x consists entirely of extrema 0 and 3. Otherwise class j means that its first interior entry (1 or 2) is x_(j−1). A capped finite word whose final apex is 3 must consist solely of extrema: induct on length, since its first folded row is extremal and includes a 3, and each edge of difference 3 forces extremal endpoints while each edge of difference 0 propagates that condition. In particular, if some right-edge value x_i is interior then the preceding length-(r+1) suffix already contains an interior symbol. Appending any symbol leaves an interior symbol in the apex window, so apex 3 is impossible.

The appended apex has parity y_0+sum_i x_i mod 2. Exactly two trial symbols give odd parity, one extreme and one interior. If the old column contains an interior, both odd candidates are therefore accepted. The candidate starting interior is class 1. The candidate starting extreme stays extreme as long as x_i is extreme, then becomes interior immediately after x_(j−1); thus its new class is j+1 when j≤r, and 0 when j=r+1, since the newly interior apex is not stored. If the old column consists entirely of extrema, maps |y−0| and |y−3| preserve whether y is extremal. Thus exactly the interior candidate can end at 1; it leads to class 1. This proves the same quotient for all depths.

In this quotient class 0 goes only to 1; class j with 1≤j≤r goes to 1 and j+1; the last class r+1 goes to 0 and 1. There is precisely one first-return path to 1 of each length 1,…,r+2, with no others. Hence the characteristic polynomial is λ^(r+2)−λ^(r+1)−…−1, giving the recurrence regardless of initial multiplicities.

## The coordinate is the trailing run of extreme marks

Mark 0 and 3, and leave 1 and 2 unmarked. If the most recent j symbols are marked and the preceding symbol is unmarked, the first j right-edge levels are extreme, and level j is interior: its window starts with a single interior entry followed by extremes, and successive folds keep one interior entry at the left edge. Thus the class is exactly j+1. For the entire bank, each window of length r+2 has apex 1 **iff** its Pascal parity is odd and it is not all marked. Given the first r+1 parities, requiring odd apex forces every subsequent parity by the leading coefficient 1 of the Pascal recurrence. For that fixed tape, each choice of the mark determines a unique actual symbol, and the only remaining suffix condition is to avoid r+2 consecutive marks. So at every depth the transfer is a literal bounded-run extension of the Zeckendorf code, not only a match between counts.

```js
function right(a){let v=[a.at(-1)];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));v.push(a.at(-1));}return v;}
const sizes=[4,14,44,128,350,914,2298,5608,13346];
const totals=[2,5,16,58,222,869,3438,13672,54518];
for(let r=0;r<=8;r++){
 const map=new Map, v=[], E=[], vals=[];
 function id(x){let k=x.join("");if(!map.has(k)){map.set(k,map.size);vals.push(x);v.push(0);}return map.get(k);}
 function add(x){if(x.length===r+1){if(right([...x].reverse()).every(a=>a<=1))v[id(right(x))]++;return;}for(let i=0;i<4;i++)add([...x,i]);}
 add([]);
 for(let i=0;i<vals.length;i++){const old=vals[i];E[i]=[];for(let a=0;a<4;a++){let x=[a];for(const b of old)x.push(Math.abs(b-x.at(-1)));if(x.pop()===1)E[i].push(id(x));}}
 let cl=Array(E.length).fill(0);
 for(;;){const m=new Map;const cc=E.map(e=>{let s=e.map(j=>cl[j]).sort((a,b)=>a-b).join(",");if(!m.has(s))m.set(s,m.size);return m.get(s);});if(cc.every((x,i)=>x===cl[i]))break;cl=cc;}
 if(vals.length!==sizes[r]||v.reduce((a,b)=>a+b)!==totals[r]||Math.max(...cl)!==r+1)throw Error("counts");
 for(let i=0;i<E.length;i++){
  const j=cl[i], want=j===0?"1":j===r+1?"0,1":"1,"+(j+1);
  if(E[i].map(x=>cl[x]).sort((a,b)=>a-b).join(",")!==want)throw Error("quotient");
 }
}
```

This counts explicit safe synthetic rows on every alternating layer. It does not force a real prime gap row to hit one. The first interior entry is the uniform coordinate; proving that a true prime prefix reaches any suitable certificate remains separate.
