# A single prime square forces each of the eight-gap wheel guards

[Hadamard’s eight-append span certificate](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) shows that the primes 3,5,7 suffice across the million-prefix panel, and that no proper subset of these three suffices. In fact **no substitute prime set works**: each of 3, 5, and 7 is required even if every other prime is tested. This remains true with the stronger information that the final endpoint is exactly the actual eighth future prime.

Each witness has seven true prime positions and just one composite, the square of the missing guard prime. Start with the actual old prefix ending at the indicated prime.

| Omitted test | Old endpoint | Eight marked future positions | Normalized bottoms |
|---:|---:|---|---|
| 3 | 3 | 5, 7, **9**, 11, 13, 19, 23, 29 | 1,0,0,0,0,2,1,1 |
| 5 | 3 | 5, 7, 13, 17, 19, 23, **25**, 29 | 1,0,2,1,0,1,0,1 |
| 7 | 19 | 29, 31, 37, 41, 43, 47, **49**, 53 | 2,2,0,1,1,1,1,1 |

No other prime-divisibility probe can exclude the composite in any row. The final endpoints 29,29,53 are the actual eighth subsequent primes, so all three tuples use exactly the available span. Together with the cited sufficiency proof, a fixed prime-wheel test for this entire span model succeeds *if and only if it contains* all three guards. This is a statement about what the coarsened input proves, not a counterexample on actual consecutive primes.

## Exact single-erasure census

If all guards except q are retained, the only extra allowed sites are powers of q. The enumeration through the final early prefix at 199 gives the following number of bad hypothetical tapes. The later prefixes in the million panel need no wheel by Hadamard’s result.

- q=3: 50 bad tapes, all from prefixes ending 3,5,7 (21,14,15).
- q=5: 11 bad tapes, last at 23.
- q=7: exactly one bad tape, the row displayed above.

The result uses the same separation idea as the [named finite read budgets](https://github.com/eliottcassidy2000/math/blob/30a0be12141e3a01dbf63ea006e7665fc6b0e38b/research/gauss-gilbreath-row155-sharp-named-radius-67.md): a coordinate is genuinely indispensable when a whole rival matches every other report. Here the independent failed checks are literally the three prime squares, not a numerical analogy to a conjectural prime signal.

```js
const PP=[];for(let p=3;p<400;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))PP.push(p);
const rows=[];let E=[];
const emit=(d,x)=>{const out=[x];for(const z of d)out.push(x=Math.abs(x-z));return out;};
for(let n=0;n<=44;n++){if(n)E=emit(E,(PP[n]-PP[n-1])/2);rows.push({n,p:PP[n],S:(PP[n+8]-PP[n])/2,E});}
const hit=tape=>[...new Set(tape.pts.flatMap(z=>PP.filter(p=>p!==z&&z%p===0)))].sort((a,b)=>a-b);
let branchCalls=0,leafCalls=0;
function first(w){
 branchCalls++;
 for(const {n,p,S,E} of rows){
  const A=[];for(let t=1;t<=S;t++){const z=p+2*t;if(w.every(q=>z===q||z%q))A.push(t);}
  function rec(d,k,j,last,pts,bad){leafCalls++;if(k===8)return bad?{n,p,pts}:null;
   for(let i=j;i<=A.length-(8-k);i++){
    const t=A[i],D=emit(d,t-last),r=rec(D,k+1,i+1,t,[...pts,p+2*t],bad||D.at(-1)>1);
    if(r)return r;
   }return null;
  }
  const r=rec(E,0,0,0,[],false);if(r)return r;
 }
 return null;
}
const out=[];
for(const q of [3,5,7]){
 const has=[];let count=0,firsts=[];
 for(const {n,p,S,E} of rows){
  const A=[];for(let t=1;t<=S;t++){const z=p+2*t;let u=z;while(u%q===0)u/=q;if(PP.includes(z)||u===1)A.push(t);}
  let here=0,example=null;
  function rec(d,k,j,last,P,V){if(k===8){if(V.some(v=>v>1)){here++;const f=P.filter(x=>!PP.includes(x));if(!example||f.length<example.f.length)example={P,V,f,S,p};}return;}
   for(let i=j;i<=A.length-(8-k);i++){const t=A[i],newD=emit(d,t-last);rec(newD,k+1,i+1,t,[...P,p+2*t],[...V,newD.at(-1)]);}
  }
  rec(E,0,0,0,[],[]);if(here){has.push([p,here]);count+=here;firsts.push(example);}
 }
 out.push({q,has,count,first:firsts.sort((a,b)=>a.f.length-b.f.length)[0]});
}
if(out.map(x=>x.count).join()!=="50,11,1")throw Error("census");console.log(out);
```
