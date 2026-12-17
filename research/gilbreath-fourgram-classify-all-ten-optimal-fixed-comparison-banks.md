# Exactly ten optimal fixed two-bit banks at sharp four-gram width

[Shannon proves the sharp budget is two](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md). Here is the full classification in the same wheel model. The input gives the pinned four-letter ends and directed four-gram inventory of a positive width-thirteen half-gap tape. A read (i,j) asks the **binary strict** question “is gap i less than gap j?” with one-based addresses. Reversing the direction is not equivalent on a tie.

**The ten banks:** every one uses (5,9), and the second read is one of
     
    (4,8) (4,9) (6,8) (7,5) (7,10)
    (8,5) (8,9) (8,12) (9,8) (11,8).

### Lower and upper certificates

For necessity five explicit common-wheel pairs suffice. Compute their directed top-row comparison difference masks. Enumerate the unordered pairs among all 156 directed binary addresses: only the ten listed hit every mask. This is an exact certificate even on the more restrictive common-start domain.

For sufficiency use [the exact 36 oriented literal-prefix templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). For each template and strict total order on its distinct labels, discard orders inconsistent with the pinned literals. If a bank does not split that order, assign every free label that comes before a fixed literal its possible positive integer values between the adjacent fixed labels. The unbounded tail of the label ordering is allowed arbitrary residues independently at each wheel prime. Discarding that order constraint on the tail is an overapproximation; allowing each tape a separate wheel start is another overapproximation. After these steps **moduli 3, 5, 7 suffice to kill every unanswered case**, with no use of an upper bound on free gaps or a guessed first-failure depth. Thus every listed bank works on all wheel-admissible records, including when starts differ.

### Exact replay

The lower section is standalone. For the upper section append after the pinned 36-template replay, replacing its last return. This reuses its `keep`, `perm`, and `ad` definitions.

```js
const witness=[[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12],[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3],8,6],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6],[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]];
const expect=[[[4,8],[5,9]],[[4,9],[5,9]],[[5,9],[6,8]],[[5,9],[7,5]],[[5,9],[7,10]],[[5,9],[8,5]],[[5,9],[8,9]],[[5,9],[8,12]],[[5,9],[9,8]],[[5,9],[11,8]]];
const searchArcs=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>[i+1,j+1])).flat().filter(([i,j])=>i!==j);
const bit=([i,j],w)=>w[i-1]<w[j-1];
const diff=(a,b,q)=>bit(q,a)!==bit(q,b);
const rec=a=>JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
function failDepth(a){let w=a.slice(),k=0;while(w.length&&w[0]===1){k++;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return k;}
for(const [a,b,d,e] of witness){
  if(rec(a)!==rec(b)||failDepth(a)!==d||failDepth(b)!==e||d===e)throw Error("bad witness");
  const O=new Set([0]);for(const w of [a,b]){let v=0;for(const x of w)O.add(v+=2*x);}
  if(O.size>=29||[2,3,5,7,11,13,17,19,23].some(p=>new Set([...O].map(x=>x%p)).size===p))throw Error("wheel");
}
const banks=searchArcs.flatMap((q,i)=>searchArcs.slice(i+1).map(s=>[q,s])).filter(B=>witness.every(([a,b])=>B.some(q=>diff(a,b,q))));
if(JSON.stringify(banks)!==JSON.stringify(expect))throw Error("lower certificate");

function counts(templates,ordered){
 return ordered.map(bank=>{
   const c=[0,0,0,0],primes=[3,5,7];
   for(const [a,b,V] of templates)for(const order of perm(V.map((_,i)=>i))){
     const ranks=V.map((_,i)=>order.indexOf(i));
     if(bank.some(q=>diff(a.map(i=>ranks[i]),b.map(i=>ranks[i]),q)))continue;
     const pinned=order.filter(i=>V[i]!==null).map(i=>V[i]);
     if(pinned.some((x,i)=>i&&x<=pinned[i-1]))continue;
     const v=V.slice();
     function fill(i,last){
       if(i===order.length){
         c[0]++;
         for(let j=0;j<primes.length;j++){
           const p=primes[j], x=a.map(k=>v[k]===null?-1:v[k]%p);
           if(!ad(a,b,V.length,p,x,false))break;
           c[j+1]++;
         }
         return;
       }
       const k=order[i];
       if(v[k]!==null){if(v[k]>last)fill(i+1,v[k]);return;}
       const bound=order.slice(i+1).find(q=>V[q]!==null);
       if(bound===undefined){fill(order.length,last);return;}
       for(let x=last+1;x<V[bound];x++){v[k]=x;fill(i+1,x);}
       v[k]=null;
     }
     fill(0,0);
   }
   return c;
 });
}
const got=counts([...keep.values()],banks);
if(JSON.stringify(got)!==JSON.stringify([[298,76,18,0],[128,42,18,0],[177,53,9,0],[175,57,9,0],[232,75,18,0],[306,76,18,0],[279,82,18,0],[298,76,18,0],[279,82,18,0],[306,76,18,0]]))throw Error("upper certificate");
```

Order and residue feasibility do different work. This characterizes fixed top-row binary banks, not arbitrary deeper comparisons, and not realizations by consecutive primes.
