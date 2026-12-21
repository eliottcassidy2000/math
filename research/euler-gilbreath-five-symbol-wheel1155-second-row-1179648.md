# Sharp second-row marked fiber on wheel 1155: 1,179,648

Combine the [sharp second-row clock on wheel 105](https://github.com/eliottcassidy2000/math/blob/ea5a6fd5ef844a7052fbefcdb93fcf5f7ed74eb1/research/gilbreath-five-symbol-wheel105-sharp-second-row-clock-33.md) and the [acyclic wheel-1155 first-row result](https://github.com/eliottcassidy2000/math/blob/f9c6fc008ef7d93872576f4bd6a689069600a04b/research/euler-gilbreath-five-symbol-wheel1155-32768-fiber.md). With five symbols and guard primes 3,5,7,11, and with the first two gaps, last raw gap with its previous difference, starting residue, entire second row, and true span specified, the largest fiber over all lengths is **1,179,648 = 36·32,768**. It is achieved at **175 raw gaps**. The initial residue is 527 and initial gaps are 3,4, taking the state to (541,4,1). The final state is (622,4,1);

**Exact boundary formulation.** Mark the final raw gap and previous difference (rather than the actual penultimate raw gap). The sharp maximum under these marks is 1,179,648. This directly compares the two difference layers at their natural state boundaries. The span in the attaining word is 625: the first two gaps spend 7, and the 173 further gaps spend 618. In the upper certificate, forget the span but keep the state (endpoint residue, last raw gap, previous absolute difference); then compute the maximum coordinate of an attainable count vector. The first two raw gaps fix one such initial state, and every realizable initial state has a two-gap representative. Componentwise domination allows exact pruning. Since the old wheel has no path of length 268 even without labels, the enumeration terminates. For the witness, add the span back as a separate register and check that the entire maximum is pinned to one value. No consecutive-prime claim is made.

```js
const W=1155,ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok),S=[],seen=new Set();
for(let r of V)for(let g=1;g<=5;g++){let p=(r-2*g+W)%W;if(!ok(p))continue;for(let h=1;h<=5;h++)if(ok((p-2*h+W)%W)){let k=[r,g,Math.abs(g-h)];if(!seen.has(k.join())){seen.add(k.join());S.push(k)}}}
const id=new Map(S.map((x,i)=>[x.join(),i])),N=S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i));

const T=S.map(([r,g,d])=>Array.from({length:5},(_,e)=>Array.from({length:5},(_,i)=>i+1).filter(h=>Math.abs(Math.abs(h-g)-d)===e&&ok((r+2*h)%W)).map(h=>id.get([(r+2*h)%W,h,Math.abs(h-g)].join()))));
function sparse(v){let nz=[],mask=0n,sum=0,key="";for(let i=0;i<N;i++)if(v[i]){nz.push(i);mask|=B[i];sum+=v[i];key+=i+":"+v[i]+",";}return {v,nz,mask,sum,key}}
let A=S.map((_,i)=>sparse(S.map((_,j)=>j===i?1:0))),best=0,n0=0,tot=0;
for(let n=1;A.length&&n<=268;n++){
 let M=new Map();for(let x of A)for(let e=0;e<5;e++){let v=new Float64Array(N);for(let i of x.nz)for(let j of T[i][e])v[j]+=x.v[i];let z=sparse(v);if(z.nz.length)M.set(z.key,z)}
 let C=[...M.values()].sort((a,b)=>b.sum-a.sum),D=[];for(let x of C)if(!D.some(y=>(x.mask&~y.mask)===0n&&x.nz.every(i=>y.v[i]>=x.v[i])))D.push(x);A=D;
 for(let x of A){tot=Math.max(tot,x.sum);for(let j of x.nz)if(x.v[j]>best){best=x.v[j];n0=n;}}
}
if(N!==1342||best!==1179648||n0!==173||tot!==2359296||A.length)throw Error("upper");
const w="00110011000302201011001100110011003000303031011210011001101201011000003003101120110100110121010211013003000001101201011001100121101303030003001100110011001101200030001100110";
let H=new Map([[id.get("541,4,1")+",0",1]]);
for(let e of w){
 const J=new Map();for(const [k,c] of H){const [i,s]=k.split(",").map(Number);
  for(let j of T[i][+e]){const a=[j,s+S[j][1]].join();J.set(a,(J.get(a)||0)+c);}
 }
 H=J;
}
if(w.length!==173||H.get(id.get("622,4,1")+",618")!==1179648)throw Error("witness");
```
