# All-span total unimodularity of cap-five fourth-row seams

The [finite seam census](https://github.com/eliottcassidy2000/abstract-structures/blob/3c1c863311c74ba70a8f78046f13bd25c7238b77/concepts/marked-path-jet-comparison/gilbreath-seam-tensor-integral-rank.md) extends to **all spans** for total unimodularity. On wheel 105, or any multiple including 1155, every exact fourth-row prefix/suffix incidence matrix with raw half-gaps from 1 through 5 is totally unimodular. Both the pinned matrix at a physical offset and the full block-diagonal sum across offsets qualify. Thus nonzero Smith factors are all 1. There is no claim of rank at most two.

## Why four steps suffice

Fix a cut index and its physical position. The legal prefix can affect the suffix only through its four-entry right-edge register, obtained from the four immediately preceding raw gaps. An inherited initial mark is allowed if it has a legal four-gap history. For a suffix of length at least four, its first four raw gaps overwrite the entire register. Hence after those first four emissions, the remaining observation and terminal-state tests are independent of the prefix. The full pinned matrix is a submatrix of the local matrix with rows given by incoming registers, columns by four legal gaps, and a 1 when they emit the required labels, with possible exact repetitions of rows or columns. For a suffix shorter than four, group the local matrix by both its requested observation and its final register; the latter still depends on the prefix.

For the unpinned matrix, fixed total span pairs each prefix span with its complementary suffix span, giving a block diagonal sum. Additional wheel primes impose tests on the two halves separately at each fixed physical cut, so merely delete rows or columns.

## Exact local certificate

Delete duplicate rows or columns, and delete rows or columns with at most one 1. These operations preserve whether a zero-one matrix is totally unimodular: duplicates cannot contribute to a nonzero minor together, and a minor using a line with at most one 1 expands along that line. Repeating these operations empties all **13,489** local matrices checked. By incoming length 1, 2, 3, 4, the counts keyed by observation alone are 169, 447, 1,057, 2,278; with terminal register also keyed, 828, 1,465, 2,603, 4,642. The replay treats both types at each length, a slight redundancy.

Cap six already fails the stronger local certificate. At residue 13 of wheel 105, for observation `10`, the three incoming registers `(6,0,2,2), (1,5,5,1), (6,0,0,2)` against suffixes `32,54,36` give rows `110,101,011`, determinant of magnitude 2. This is a local dictionary minor, not a full fixed-span fiber: the three columns do not all have the same span.

```js
function audit(W,cap){
 const gcd=(a,b)=>b?gcd(b,a%b):a, ok=x=>gcd((x%W+W)%W,W)===1;
 const words=[[[]]];
 for(let j=1;j<=4;j++)words.push(words[j-1].flatMap(w=>Array.from({length:cap},(_,i)=>[...w,i+1])));
 const end=(p,w)=>w.every(g=>ok(p+=2*g));
 function step(E,g){let A=[g],x=g;for(const y of E)A.push(x=Math.abs(x-y));return A}
 const C={},bad=[];
 const unique=(arr,key)=>[...new Map(arr.map(x=>[key(x),x])).values()];
 for(let p=0;p<W;p++)if(ok(p)){
  const E=unique(words[4].filter(w=>{let q=p-2*w.reduce((x,y)=>x+y);return ok(q)&&end(q,w)}).map(w=>w.reduce(step,[])),x=>x.join());
  for(let j=1;j<=4;j++){
   const cols=words[j].filter(w=>end(p,w)),tabs=new Map;
   for(let x=0;x<E.length;x++)for(let y=0;y<cols.length;y++){
    let F=E[x],o="";
    for(let g of cols[y]){let A=step(F,g);o+=A.pop();F=A;}
    for(const key of ["o:"+o,"s:"+o+":"+F.join()]){
     if(!tabs.has(key))tabs.set(key,new Map);
     const T=tabs.get(key);T.set(y,(T.get(y)||0n)|(1n<<BigInt(x)));
    }
   }
   for(const [key,B] of tabs){
    C[j+key[0]]=(C[j+key[0]]||0)+1;
    const masks=[...new Set(B.values())];
    let A=E.map((_,i)=>masks.map(m=>Number(m>>BigInt(i)&1n)));
    for(;;){
     const size=A.length+(A[0]?.length||0);
     A=unique(A,a=>a.join()).filter(a=>a.filter(Boolean).length>1);
     const seen=new Set, keep=(A[0]||[]).map((_,y)=>{const c=A.map(a=>a[y]).join("");if(seen.has(c)||c.split("1").length<=2)return false;seen.add(c);return true;});
     A=A.map(a=>a.filter((_,y)=>keep[y]));
     if(A.length+(A[0]?.length||0)===size)break;
    }
    if(A.length)bad.push([p,key]);
   }
  }
 }
 return {C,bad};
}
const {C,bad}=audit(105,5);
if(bad.length||Object.values(C).join()!=="169,828,447,1465,1057,2603,2278,4642")throw Error("certificate");
console.log(C);
```

This removes a possible characteristic-dependent obstruction in the cap-five wheel model. It does not certify prime adjacency or rule out an ordinary rank-three seam. An independent wheel-1155 census still finds no pinned rank-three minor among the 642 primitive groups through span 52.
