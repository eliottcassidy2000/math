# The first two near-saturation horizons for the cap-five Gilbreath edge

In the [mod-3 plateau test](https://github.com/eliottcassidy2000/math/blob/66c67078705099433aae78342a5fea710a00bd63/research/gilbreath-mod3-edge-drive-and-wheel-saturation-horizons.md), positive half-gaps at most five have cumulative edge drive S_r≤3r+3 for r≥2, and equality corresponds to a finite wheel graph. The first two units of deficit have a comparably small exact graph. The **last lengths r** permitting S_r≥3r+3−d are:

| Full wheel (odd part used) | d=0 | d=1 | d=2 |
|---|---:|---:|---:|
| 7# (105) | 32 | **32** | **32** |
| 11# (1155) | 22 | **23** | **24** |
| 13# (15015) | 21 | **21** | **21** |
| 17# (255255) | 21 | **21** | **21** |

In particular on 7#, **the first loss at length 33 is at least three units, not just one**, and on 13# the same happens at length 22. This is for wheel-admissible gap words, hence a necessary local bound for actual consecutive primes above the wheel primes when the five cap applies. No claim about longer windows of genuine primes or the leading-one wall is made.

## Why a two-unit deficit never needs a return state

The mod-3 lemma bounds all rows from fold 2 onward by 3. Write b_t for the edge, and charge initial loss (5−b_0)+(4−b_1), followed by 3−b_t at each fold t≥2. To jump to 3 from a value below 3, the previous edge must be 0: the neighbor also lies in [0,3], and the only pairs at distance 3 are 0/3 and 3/0. Zero alone costs three. For total deficit d≤2, therefore, all values 3 from fold 2 onward form one **initial** plateau followed by at most d smaller entries. If r≥d+3, there must be such a plateau: a word with no plateau pays at least r−2. This rules out arbitrarily long hidden exits and returns.

For a prefix of length n≥3 supporting the plateau, the second-fold row must be (3,0,…,0). Indeed every next 3 needs a zero on its right; a zero edge through the first t folds forces the first t+1 inputs to be zero by unique endpoint propagation. Equivalently, the first-fold row has the form (b_1,δ,…,δ), where |b_1−δ|=3. Track last position mod the wheel, last original half-gap, δ and the initial loss. A plateau step must change the last gap by exactly δ. At any plateau node try one or two extra gaps, starting with a change different from δ. Two words merged by this state at the same length n have the same initial loss and second-fold plateau row; for each identical added suffix the only new second-fold entries are determined by δ, the last half-gap and those appended gaps. Thus one representative per state suffices for the exact terminal charge. If all state sets eventually empty, no longer near-saturation words have been missed.

This extends the [aperiodic edge threshold](https://github.com/eliottcassidy2000/math/blob/aff0dbc38619fed382f99d91d0792944d6e6597f/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md) beyond exact equality. It stops at deficit two: at deficit three a zero can reopen the maximally driven branch.

## Replay

```js
function edge(w){
 const a=[];
 while(w.length){a.push(w[0]);w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}
 return a;
}
function run(P){
 const ok=x=>[3,5,7,11,13,17].every(p=>P%p || x%p);
 let layer=new Map(),best=[0,0,0],seen=new Set(),N=2;
 function add(M,x,g,d,p,w){
  const k=[x,g,d,p].join(",");
  if(!M.has(k)) M.set(k,{x,g,d,p,w});
 }
 for(let x=0;x<P;x++) if(ok(x))
 for(let a=1;a<=5;a++) if(ok((x+a)%P))
 for(let b=1;b<=5;b++) if(ok((x+a+b)%P))
 for(let c=1;c<=5;c++) if(ok((x+a+b+c)%P)){
  const h=Math.abs(a-b),d=Math.abs(b-c),p=9-a-h;
  if(p<=2 && Math.abs(h-d)===3) add(layer,(x+a+b+c)%P,c,d,p,[a,b,c]);
 }
 const improve=(p,n)=>{for(let d=p;d<=2;d++)best[d]=Math.max(best[d],n)};
 while(layer.size){
  ++N;
  const key=[...layer.keys()].sort().join(";");
  if(seen.has(key)) throw Error("cyclic plateau");
  seen.add(key);
  const next=new Map();
  for(const z of layer.values()){
   improve(z.p,N);
   for(let a=1;a<=5;a++){
    const x=(z.x+a)%P;
    if(!ok(x)) continue;
    const w=z.w.concat(a);
    if(Math.abs(a-z.g)===z.d){add(next,x,a,z.d,z.p,w);continue;}
    const p=z.p+3-edge(w).at(-1);
    if(p>2) continue;
    improve(p,N+1);
    for(let b=1;b<=5;b++) if(ok((x+b)%P)){
     improve(p+3-edge(w.concat(b)).at(-1),N+2);
    }
   }
  }
  layer=next;
 }
 return best;
}
const rows=[105,1155,15015,255255].map(run);
if(JSON.stringify(rows)!=="[[32,32,32],[22,23,24],[21,21,21],[21,21,21]]")
 throw Error(JSON.stringify(rows));
```
