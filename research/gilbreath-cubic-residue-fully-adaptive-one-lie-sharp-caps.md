# Fully adaptive cubic residues need cap 23, not 37, for four reads against one lie

The [four-read fixed-bank frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/384a801ff88ee238d97f9e48ccc0c8d13d20ba22/concepts/guarded-computation/gilbreath-swap-cubic-residue-one-error-frontier.md) lets the first two exact moments choose a whole residue bank. Instead we let **each possibly wrong residue reply choose the next modulus**. On the same 14-swap fiber, this strictly improves the minimum cap.

| Further queries | Normalized square-sum cap, with feedback | Raw cubic cap, with feedback |
|---:|---:|---:|
| 3 | 137 | 169 |
| 4 | 19 | 23 |
| 5 | 13 | 19 |
| 6 | 11 | 17 |
| 7 | 11 | 13 |

Rereads are allowed, exactly as for the fixed-bank comparison. Three is the first possible number of further queries; every listed bound is worst-case over the 2,650 known first-two-moment fibers. For comparison, choosing all four moduli from the first two moments but not from the replies needs 33 normalized or 37 raw. The smallest possible cap at any number of queries remains 11 normalized or 13 raw, and feedback reaches them in six and seven reads, respectively. The older fixed universal banks at those caps need eleven and nine.

## Exact two-layer recurrence

Keep two disjoint subsets of the known fiber: A has spent no lie, B has spent its one lie. For a residue query q let G be the input candidates giving the returned residue. The next state is
     
    A' = A∩G,     B' = (B∩G) ∪ (A\G).

A reply absent from all live candidates is the special case G=∅. Success means at most one live candidate after the query budget. For each state and deadline try all permissible q, and accept a query only when every live reply branch succeeds. The recursion both certifies impossibility and gives an explicit policy by remembering the passing q. It uses the full residue, not just a match bit.

A raw modulus m transports the truthful residues to normalized residues modulo m/gcd(m,72), by an invertible affine read on its image. A reported residue outside the image necessarily uses the lie and may be mapped to any effective reply; it therefore cannot make the adaptive game harder than the effective alphabet. Conversely an adversary can choose all replies within the affine image, so the games are equivalent. A modulus may also be discarded if another available effective modulus is its multiple: read the multiple and reduce its reply to simulate the smaller query. Neither simplification depends on the state.

Two distinct A candidates cannot be separated with only two remaining queries: answer the first as one and, on that actual branch, answer the second as the other. One A and one B cannot be separated with one query. These are exact rejection rules. In particular three queries force the opening residue to separate the complete fiber, and repeating a separating modulus three times suffices. The previous [clean audit](https://github.com/eliottcassidy2000/math/blob/7a4e5881d07d3867c32c85978ea86d6e61e8ccab/research/gilbreath-wheel128-sharp-cubic-moment-moduli.md) gives the first row.

## Replay

The certificates at each proposed cap and the cap immediately below it are exhaustive. All candidate subsets here fit in a 30-bit mask. The pair (5,331) has a difference of 2520, common to all effective moduli at normalized cap 10. The pair (5,315) has difference 2310, common at raw cap 12. These already prove the cap floors even with unlimited feedback.

```js
function run(){
 const J=[15,29,34,47,49,64,66,84,91,96,101,110,117,122],F=new Map;
 for(let m=0;m<16384;m++){let c=0,s=0,u=0;for(let j=0;j<14;j++)if(m>>j&1){c++;s+=J[j];u+=J[j]**2;}const k=c+":"+s,a=F.get(k)??[];a.push(u);F.set(k,a);}
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function covers(H,D,K,distinct=false){
  const qs=[...new Set(Array.from({length:H-1},(_,j)=>(j+2)/gcd(j+2,K)))];
  const q=qs.filter(v=>v>1&&(distinct||!qs.some(w=>w!==v&&w%v===0)));
  for(const [key,V] of F){
   const all=(1<<V.length)-1;if(V.length<2)continue;
   const G=q.map(v=>{const a=new Int32Array(v);for(let i=0;i<V.length;i++)a[V[i]%v]|=1<<i;return [...a].filter(Boolean);});
   const mem=new Map;
   const solve=(a,b,d)=>{
    if(!((a|b)&((a|b)-1)))return true;if(!d)return false;
    if(((a&(a-1))&&d<3)||(a&&b&&d<2))return false;
    const key=a+":"+b+":"+d;if(mem.has(key))return mem.get(key);
    let pass=false;
    for(let qi=0;qi<G.length;qi++){const groups=G[qi];let ok=true, covered=0;
     for(const g of groups){let A=a&g,B=(b&g)|(a^A);if(!((a|b)&g))continue;covered++;
       if(!solve(A,B,d-1)){ok=false;break;}}
     // An impossible residue (or a residue belonging only to already-eliminated
     // candidates) spends the lie for every zero-error candidate.
     if(ok&&covered<q[qi]&&!solve(0,a,d-1))ok=false;
     if(ok){pass=true;break;}
    }
    mem.set(key,pass);return pass;
   };
   if(!solve(all,0,D))return {ok:false,key,n:V.length,V};
  }
  return {ok:true};
 }
 return covers;
}
const covers=run();
const cases=[
 [1,4,19,"5:377"],[1,5,13,"7:487"],[1,6,11,"5:297"],
 [72,4,23,"5:322"],[72,5,19,"8:598"],[72,6,17,"4:345"],[72,7,13,"5:315"]
];
for(const [k,d,H,w] of cases){
 const bad=covers(H-1,d,k);
 if(!covers(H,d,k).ok||bad.ok||bad.key!==w)throw Error([k,d,H,bad]);
}
```

This corrects one erroneous residue on a known finite wheel fiber. The trusted moments themselves are outside the error budget. It is not a prime-wall statement.
