
# The last usable depth for the residue-zero 3-vs-4 gap-budget read

Take an eleven-site run from the residue-zero prime-gap model: its ten full gaps are 6 or 12, with at most four 12s. The target is only to decide whether the number of 12s is three or four, not the entire word. For starts above 19 there are ten admissible words, two with three and eight with four. See the [wheel frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md) and [four actual four-defect witnesses](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md). This is an exact readout of the admissible menu; the lower bounds do not presume both classes are actual at every height.

**The cutoff is exactly depth five.** Depth counts from the starting gap row (depth zero). At depth six and deeper the entire triangle already identifies four pairs across budgets, so even an error-free adaptive reader cannot decide the budget on this menu. At depth five and deeper, with no physical cell rereads, the fixed target-distance budgets are:

| Required cross-class Hamming distance | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Minimum reads | 2 | 4 | 6 | 8 | 10 |
| Number of optimal banks | 3 | 12 | 16 | 11 | 1 |

Distance six is impossible in that window. Here distance 2t+s+1 corrects t wrong returned bits and s erasures. With one wrong bit and feedback, **five** clean physical addresses in the worst case suffice, versus six fixed. The optimum uses at most five sequential queries; it need not ask the same five addresses on each run.

## Exact loss and a lower bound not based on replay

Write the original normalized gap vector as 1+e, where e is the 12-gap bit vector. At positive depth the absolute differences of the integers are exactly the XOR rows Dᵗe with D=1+S. This uses the integer cap, not just a congruence. Decimal word identifiers encode the bit at the leftmost site as the least significant bit. The *two* three-defect words are 70 and 392. Below are the four indistinguishable cross-budget pairs from depth six: (70,564), (70,708), (392,141), (392,177). One member, 708, actually occurs at prime 159262433347. The collisions refer to the word menu, not two attained consecutive-prime starts.

For the fixed lower bound give one unit of demand to each of four pairs: (70,141), (70,547), (70,564), (392,547). Every depth-five-or-later physical port separates at most two of these four. Achieving distance d therefore costs at least 4d/2=2d. A single nested bank attains every lower bound: add the following five ordered pairs of ports, taking the first d pairs, with coordinates (depth, zero-based column):
`[[[5,0],[8,1]],[[5,2],[7,1]],[[5,1],[6,2]],[[5,3],[6,1]],[[5,4],[8,0]]]`.
The full window has a pair at distance five, so the sixth distance cannot be reached. Enumerating the 32,768 subsets gives the multiplicities in the table.

For feedback with one wrong bit keep two disjoint sets of candidate words, consistent with zero or exactly one error. For a query with true-bit-one set Q and answer 1, update (A,B)→(A∩Q,(B∩Q)∪(A∖Q)); take the complementary Q for answer 0. The recursion branches over every never-read address. Stop when all surviving words have the same budget. This is an exact finite decision problem, not an average-case model: four queries fail and five succeed. The program below checks minimum and sufficiency independently of the closed lower bound for fixed reads.

## Replay

```js
const T=[];
for(let m=0;m<1024;m++){
 const b=m.toString(2).replaceAll("0","").length;if(b>4)continue;
 let L=[0];for(let i=0;i<10;i++)L.push(L.at(-1)+6+6*(m>>i&1));
 if([5,7,11,13,17,19].every(p=>new Set(L.map(x=>x%p)).size<p))T.push({m,b});
}
const D=[];
for(let t=5;t<=9;t++)for(let i=0;i<10-t;i++){
 let mask=0;
 for(const [k,{m}] of T.entries()){let bit=0;for(let j=t;;j=(j-1)&t){bit^=m>>(i+j)&1;if(!j)break;}mask|=bit<<k;}
 D.push({t,i,mask});
}
const P=[];
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(T[i].b!==T[j].b)
 P.push([T[i].m,T[j].m,D.reduce((s,x,k)=>s|((((x.mask>>i)^(x.mask>>j))&1)<<k),0)]);
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const L=Array(6).fill(Infinity),C=Array(6).fill(0);
for(let s=0;s<1<<D.length;s++){let d=Math.min(...P.map(p=>pc(p[2]&s))),c=pc(s);
 if(c<L[d]){L[d]=c;C[d]=0;}if(c===L[d])C[d]++;}
if(L.join()!=="0,2,4,6,8,10"||C.join()!=="1,3,12,16,11,1")throw Error("fixed");
const future=D.reduce((s,x,k)=>s|((x.t>=6)<<k),0);
if(P.filter(p=>!(p[2]&future)).map(p=>p.slice(0,2).join(":")).join()!=="70:564,70:708,141:392,177:392")throw Error("blind");
const probes=[[[5,0],[8,1]],[[5,2],[7,1]],[[5,1],[6,2]],[[5,3],[6,1]],[[5,4],[8,0]]];let S=0;
for(const [j,v] of probes.entries()){
 for(const [t,i] of v)S|=1<<D.findIndex(x=>x.t===t&&x.i===i);
 if(Math.min(...P.map(p=>pc(p[2]&S)))!==j+1)throw Error("nested");
}
const M=(1<<T.length)-1, B3=T.reduce((s,x,i)=>s|((x.b===3)<<i),0),memo=new Map();
function win(a,b,u,d){
 const v=a|b;if(!(v&B3)||!(v&(M^B3)))return true;if(!d)return false;
 const k=[a,b,u,d].join();if(memo.has(k))return memo.get(k);
 for(let i=0;i<D.length;i++)if(!(u>>i&1)){
 const z=u|1<<i, p=D[i].mask,q=M^p;
 if(win(a&p,(b&p)|(a&q),z,d-1)&&win(a&q,(b&q)|(a&p),z,d-1)){memo.set(k,true);return true;}
 }
 memo.set(k,false);return false;
}
if(win(M,0,0,4)||!win(M,0,0,5))throw Error("feedback");
```
