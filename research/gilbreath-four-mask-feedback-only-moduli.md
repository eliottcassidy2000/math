# Four guarded reports: feedback unlocks 14, 20 and 21

In the [fixed four-mask modulus audit](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), each report of a four-bit mask x is the mod-q product of the guarded factors max(1,s+1-4j) for selected sites, with 0<=s<16. One symbol can be wrong. The question here is whether each new row, selected after seeing the earlier reported symbols, can help.

**The first adaptive-only modulus is 14.** Four adaptive reports work at q=14,20,21, even though no fixed four reports work at these moduli. Through 30 these are the *only* feedback-only cases. The first modulus overall stays 11 (fixed or adaptive). Neither 12 nor 18 allows four reports even with feedback, although smaller moduli do. The answer is about the multiplicative partitions supplied by the guarded palette, not just the number of possible symbols.

## Exact decision-state recurrence

Let A be masks still compatible with the transcript without a fault, and B those compatible only by spending their fault. For a row whose fiber at symbol y is M, the new disjoint sets are A' = A∩M and B' = (B∩M) ∪ (A\M). A state is won immediately if |A∪B|<=1. Otherwise it is won in d steps iff some allowed report makes all q resulting states won in d-1 steps. Including the empty fibers is necessary: a false reply may be outside the image of the chosen row.

Two pruning rules:
* At most one mask can remain unfaulted with two reports to go. If two honest candidates have different next symbols, follow the symbol of one and spend the other's fault. At the last query, the first can lie to match the second; if their next symbols already agree, the obstruction is at least as strong. At one report any unfaulted candidate makes recovery impossible unless it is already the sole survivor.
* For an adaptive tree of depth d, each unfaulted mask can generate exactly 1+d(q-1) transcripts by staying truthful or lying in one position and otherwise following the resulting truthful path. Each spent mask generates one. Successful trees have disjoint transcript sets, giving the pruning count.

For fixed rows a distance-three bank exists iff every pair of its four rows separates the 16 masks. Thus the old clique criterion still gives the correct *fixed* comparison, including the possibility of repeated rows when a single row is injective. The transcript recurrence is not equivalent to that clique test.

Examples of initial choices from the adaptive tree: at 14 ask (s,S)=(9,5), then use (13,10) after 1 or 2 and (13,14) after 6 or 10; the remaining answers have already used the lie. At 20 ask (11,7), and at 21 ask (5,3). The replay below checks every adaptive branch, without assuming the first two reports are correct. Returning the first successful row instead of a boolean recovers a decision tree with the same recurrence.

```js
function solve(q,depth=4){
 const U=65535,R=new Map(),pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 for(let s=0;s<16;s++)for(let S=0;S<16;S++){let a=Array(q).fill(0);for(let x=0;x<16;x++){let y=1;for(let j=0;j<4;j++)if((S&x)>>j&1)y=y*Math.max(1,s+1-4*j)%q;a[y]|=1<<x;}let id=a.filter(Boolean).sort((a,b)=>a-b).join(",");if(!R.has(id))R.set(id,{s,S,a});}
 const rows=[...R.values()],mem=new Map();
 function rec(A,B,d){
 if(pc(A|B)<=1)return true;if(!d||(d<=2&&pc(A)>1)||(d===1&&A)||pc(A)*(1+d*(q-1))+pc(B)>q**d)return false;
 let id=A+','+B+','+d;if(mem.has(id))return mem.get(id);
 let ok=false;for(let r of rows)if(r.a.every(m=>rec(A&m,(B&m)|(A&~m),d-1))){ok=true;break;}
 mem.set(id,ok);return ok;
 }
 const singleton=rows.some(r=>r.a.every(m=>pc(m)<=1));
 const E=rows.map((a,i)=>rows.flatMap((b,j)=>i<j&&a.a.every(m=>b.a.every(n=>pc(m&n)<=1))?[j]:[]));
 const fixed=singleton||E.some((e,i)=>e.some(j=>E[j].some(k=>e.includes(k)&&E[k].some(l=>e.includes(l)&&E[j].includes(l)))));
 return {adaptive:rec(U,0,depth),fixed,singleton}
}
const AF=[11,13,14,15,16,17,19,20,21,22,23,24,25,26,27,28,29,30];
const FX=AF.filter(q=>![14,20,21].includes(q));
for(let q=2;q<=30;q++){
  const a=solve(q);
  if(a.adaptive!==AF.includes(q)||a.fixed!==FX.includes(q))throw Error(q);
}
```

The conceptual distinction parallels the [marked-bit transversal](https://github.com/eliottcassidy2000/abstract-structures/blob/c5308e11d656d79945137718756458e0bda2810f/abstract-concepts/marked-bits-versus-complete-low-residue-cooling.md): demanding every pair work is a fixed-bank constraint on the whole register; conditional audits only need to separate differences that survive the answers already seen. This is a four-bit observation result, not a prime occurrence or Gilbreath proof.
