# Gap-14 prime cones lose height four at depth 51

For consecutive odd primes with ordinary gaps at most **14**, every half-gap apex at depth **51** or later belongs to \(\{0,1,2,3\}\). Depth 50 still has six residue-admissible words with literal apex 4. Thus the cutoff is sharp in the residue model, not known sharp for actual primes. Unlike the [gap-12 cutoff](./nemenyi_gilbreath_gap12_sharp_binary_depth68_20261212.md), this neither establishes ternary nor binary entry.

## The two small primes remove 6 and 5

Use \(Dg_i=|g_{i+1}-g_i|\) for half-gaps \(g_i\in\{1,\ldots,7\}\). For primes above 5, depth 1 cannot be 6: that needs adjacent 1 and 7 in either order, and their three partial sums already occupy all classes modulo 3. Thus row 1 is bounded by 5. If an apex at depth 3 were 5, all three row-1 ancestors would be in \(\{0,5\}\) by maximum rigidity. The corresponding four raw half-gaps would all be congruent modulo 5, with some adjacent pair differing by 5. The common residue is nonzero because the only such pairs are \((1,6)\) and \((2,7)\). The five marked positions would then occupy every class modulo 5. Hence depth 3 is bounded by 4.

## Local wheel matrix and terminal read

Maximum rigidity in a strip bounded by \(M\) is elementary: if all child values are \(0\) or \(M\), their parent strip is congruent throughout modulo \(M\). If at least one child is \(M\), its two parents are \(0,M\), so every parent is an endpoint. The parent strip again contains at least one \(M\). Induction starts at the single apex \(M\).

Apply this with \(M=4\). Every apex-4 cone at depth 51 has every contiguous four-gap window's third difference in \(\{0,4\}\). On the wheel through 13, store the residue of the last marked position and the last three gaps. The transition appends one gap via a legal site and checks that third difference. In the coordinate \(x=(p-1)/2\) the step is the half-gap and the forbidden residue is \((q-1)/2\) modulo each wheel prime \(q\). This is an acyclic matrix: the wheel has a gap of 11 in half-gap coordinates, exceeding the step cap 7. The longest-suffix recursion counts all feasible wing lengths, then a depth-limited walk lists the candidate words.

| Apex depth | Wheel words | Fully residue-admissible | Literal apex 4 |
|---:|---:|---:|---:|
| 50 | 15,176 | 6 | 6 |
| 51 | 15,354 | 2 | 0 |

The wheel counts in the table are distinct raw words. Further primes up to the number of sites suffice for the full residue test. The two survivors at depth 51 are therefore not rejected by the sieve: their row-3 strip is \(4b_i\) with binary \(b_i\), and its last Pascal bit is zero. The replay checks that bit by evaluating the unsigned triangle. The few possible odd starts up to 53 are checked directly so that equality to a sieve prime cannot cause an exception. Closure under absolute difference propagates the bound.

One sharp depth-50 witness is the normalized word

    567212343276545676561216567654561654567654321276543

of ordinary span 456. It misses a residue class at every prime but is not claimed to occur in actual primes.

## Exact replay

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function ap(a){for(let n=a.length;n>1;)a=D(a),n--;return a[0]}
function make(P,C=7){
 const W=P.reduce((a,b)=>a*b,1),ok=new Uint8Array(W).fill(1);for(const p of P)for(let x=(p-1)/2;x<W;x+=p)ok[x]=0;
 const x=[];for(let i=0;i<W;i++)if(ok[i])x.push(i);
 const m=Math.max(...x.map((y,i)=>y-(i?x[i-1]:x.at(-1)-W)));return {W,ok,m};
}

function census(P,Lo,Hi){
 const {W,ok,m}=make(P);const M=new Map();const nxt=(x,c)=>{
  const out=[];for(let g=1;g<=7;g++){
   const y=(x+g)%W;if(ok[y]&&[0,4].includes(ap([...c,g])))out.push([y,[...c.slice(1),g],g]);
  }return out;
 };
 function f(x,c){
  const u=x*512+(c[0]<<6)+(c[1]<<3)+c[2];if(M.has(u))return M.get(u);
  let b=0;for(const [y,v] of nxt(x,c))b=Math.max(b,1+f(y,v));M.set(u,b);return b;
 }
 const starts=[];let top=0;
 function start(x,w){
  if(w.length===3){const d=f(x,w)+3;top=Math.max(top,d);if(d>=Lo)starts.push([x,w,d]);return;}
  for(let g=1;g<=7;g++){const y=(x+g)%W;if(ok[y])start(y,[...w,g]);}
 }
 for(let x=0;x<W;x++)if(ok[x])start(x,[]);
 const S=Array.from({length:Hi+1},()=>({raw:0,word:new Set(),valid:0,high:0,ex:null}));
 function check(w){
  const t=S[w.length];t.raw++;
  const z=w.join("");if(t.word.has(z))return;t.word.add(z);
  const x=[0];for(const h of w)x.push(x.at(-1)+h);
  if([17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83].some(p=>p<=x.length&&new Set(x.map(y=>y%p)).size===p))return;
  t.valid++;if(ap(w)===4){t.high++;t.ex??=z;}
 }
 function dfs(x,c,w){
  if(w.length>=Lo)check(w);if(w.length===Hi)return;
  for(const [y,v,g] of nxt(x,c))if(w.length+1+f(y,v)>=Lo){w.push(g);dfs(y,v,w);w.pop();}
 }
 for(const [x,w] of starts)dfs(x,w.slice(),w);
 return {top,n:starts.length,states:M.size,table:S.map(({raw,word,valid,high,ex},n)=>[n,raw,word.size,valid,high,ex]).slice(Lo)};
}

const r=census([3,5,7,11,13],51,52);
const want=[[51,15592,15176,6,6],[52,15702,15354,2,0]];
if(JSON.stringify(r.table.map(x=>x.slice(0,5)))!==JSON.stringify(want))throw Error("census");
const P=[];for(let n=2;n<=1000;n++)if(P.every(p=>n%p))P.push(n);
for(let i=1;P[i]<=53;i++){
 const g=P.slice(i+1,i+53).map((q,j)=>(q-P[i+j])/2);
 if(g.length!==52||(Math.max(...g)<=7&&ap(g)>3))throw Error("small prime");
}
console.log(r);
```
