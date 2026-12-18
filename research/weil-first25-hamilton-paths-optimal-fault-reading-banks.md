# Ten paths on the first 25: exact edge-read and parity-read budgets

At size 25 the ten square-sum Hamilton paths are all oriented uniquely by starting at the leaf 18. The [marked port split](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md) divides them into four and six; the [marked gcd ledger](https://github.com/eliottcassidy2000/numerology/blob/4832c19a7927ce0d31881c10f9bfd24a140079d5/atlases/first-25-farey-square-sum-cycle-defect.md) gives an exact cycle register, but a path has an unknown terminal and is a relative cycle. These are separate from restoring enough edges to *allow* a path. Here a read is a value returned by an observer about an unknown one of the ten actual paths.

| Model | Clean | One erasure | One wrong bit |
|---|---:|---:|---:|
| Distinct individual edge-presence bits | 8 | 15 | impossible, even reading all 32 |
| Arbitrary XOR checks on edge-presence bits | 4 | 5 | 7 |

There are exactly 192 optimal clean individual-edge banks and a unique optimal 15-edge erasure bank. If the ten gcd>1 edge-presence bits are already known, they leave five distinct signatures, with fibers of sizes 1,2,2,2,3; four extra primitive-edge queries are necessary and sufficient for clean decoding. This explains exactly why a cycle register does not identify the path when the terminal is unmarked.

## Optimal parity construction

The four information bits are the XORs of these pairs of edge-presence bits:
```
(1–3, 4–5)    (3–6, 4–12)    (3–13, 2–14)    (2–7, 1–24).
```
They give ten distinct words. Add their total parity for a one-erasure five-read bank. For one error let the four bits be x₁,x₂,x₃,x₄ and add x₁+x₂+x₄, x₁+x₃+x₄, x₂+x₃+x₄ over F₂. The seven syndrome columns then list all seven nonzero three-bit columns; this is the binary Hamming code, here wired directly to the physical square-sum edges. Four clean reads are necessary by cardinality; one erasure otherwise allows at most eight words by projecting away one coordinate of a four-bit distance-two code. For one error the ten radius-one balls in length six need 70 sites, exceeding 64, so the seven-read construction is optimal even among unrestricted binary checks. In contrast one appended binary check, even nonlinear, cannot turn the unique 15-raw-read bank into a one-error code: its exact distance-two graph contains a K₄, so this check would have to assign four distinct values. Two appended parities do work; the pair below does so using nine total edge incidences.

## Verified bounds

The underlying mechanisms are [rooted square-sum port gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), [retaining actual matrix read coordinates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), and [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md). The models in the table are nonadaptive; we are not claiming optimal decision-tree time. Tally the ten paths from the unique leaf, discard the 15 constant edge bits, and the 17-bit variable mask has 45 pair differences. A bank meets distance d exactly when every pair difference meets its read set in at least d sites. Exhausting the 2^17 read masks certifies the direct counts, not a statistical approximation.

```js
const G=(a,b)=>b?G(b,a%b):a, E=[], A=Array.from({length:26},()=>[]);
for(let b=2;b<=25;b++)for(let a=1;a<b;a++)if([4,9,16,25,36,49].includes(a+b)){
 const i=E.length;E.push([a,b,G(a,b)]);A[a].push([b,i]);A[b].push([a,i]);
}
const paths=[];
function dfs(x,S,F,d){
 if(d===25){paths.push(F);return;}
 for(const [y,i] of A[x])if(!(S&(1<<y)))dfs(y,S|(1<<y),F|(1n<<BigInt(i)),d+1);
}
dfs(18,1<<18,0n,1);
if(paths.length!==10)throw Error("paths");
const ix=E.map((e,i)=>i).filter(i=>new Set(paths.map(f=>f>>BigInt(i)&1n)).size>1);
const word=f=>ix.reduce((a,i,j)=>a|(Number(f>>BigInt(i)&1n)<<j),0);
const W=paths.map(word),P=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)P.push([i,j,W[i]^W[j]]);
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const old=ix.reduce((a,i,j)=>a|((E[i][2]>1?1:0)<<j),0);
function optimum(have,d){
 let min=18,c=0,sol=-1;
 for(let s=0;s<1<<ix.length;s++){
  const q=pc(s);
  if((s&have)||q>min||P.some(([i,j,p])=>pc(p&(s|have))<d))continue;
  if(q<min){min=q;c=0;sol=s;}c++;
 }
 return [min,c,sol];
}
const a=optimum(0,1),b=optimum(0,2);
if(a.slice(0,2).join()!=="8,192"||b.join()!=="15,1,32767"||optimum(old,1).slice(0,2).join()!=="4,8")throw Error("minimum");
if(Math.min(...P.map(p=>pc(p[2])))!==2)throw Error("raw distance");
const edge=(a,b)=>1<<ix.findIndex(i=>E[i][0]===a&&E[i][1]===b), mask=(L)=>L.reduce((s,e)=>s^edge(...e),0);
const four=[[[1,3],[4,5]],[[3,6],[4,12]],[[3,13],[2,14]],[[2,7],[1,24]]].map(mask);
if(new Set(W.map(w=>four.map(r=>pc(w&r)%2).join(""))).size!==10)throw Error("information");
const K=[3,6,8,9];for (const j of K)for(const i of K)if(i<j&&pc((W[i]^W[j])&b[2])!==2)throw Error("clique");
const parity1=mask([[1,3],[1,8]]),parity2=mask([[1,3],[4,5],[3,6],[2,7],[4,12],[3,13],[2,14]]);
if(P.some(([i,j,p])=>pc(p&b[2])+(pc(p&parity1)%2)+(pc(p&parity2)%2)<3))throw Error("repair");
```
