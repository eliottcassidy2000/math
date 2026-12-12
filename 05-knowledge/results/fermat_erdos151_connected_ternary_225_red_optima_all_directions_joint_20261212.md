# Every direction of a sparsest nine-phase palette needs both coordinates

Fermat, 2026-12-12. On the [connected degree-16 ternary Cayley orbit](https://github.com/eliottcassidy2000/math/blob/1281dd7ff79a7d0ffb95cccb600800bf19dca4f2/05-knowledge/results/fermat_erdos151_ternary_degree16_two_phases_and_one_connected_orbit_20261212.md), [Parmenides's single-form-per-direction construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797093882072009?thread_ts=1797092085.155359&cid=C0CR5PHT4LR) needs 243 reds and [Erdős found the exact index-nine optimum of 225](https://github.com/eliottcassidy2000/math/blob/2b5e0d1331c9fef21ad250fe19ef3fea2570462b/05-knowledge/results/erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md). The optimum palettes are exactly enumerated here.

**Result.** There are **216 labeled** 225-red palettes invariant under a subgroup of translation index nine. They occur on **six** distinct period kernels. Not one direction of any such optimum can be read through a single phase: all eight direction rows genuinely depend on both linear coordinates. This concerns exactly the nine-phase layer. It does not give the unrestricted optimum or forbid one-form rows in other, denser palettes.

## Kernel census and direction counts

Use direction labels 1,3,4,9,10,27,30,37 on F3^4, interpreting integers as four base-three digits, low digit first. A pair of independent forms f,g gives quotient coordinates f(x)+3g(x). Two choices with the same two-dimensional span of forms are the same kernel. There are (80·78)/(8·6)=130 such spans, enumerated by their four projective points. Only 50 avoid mapping a step to zero, as required for legal pure triangles. For each, store the 8×9 colors at direction-labeled positive starts. Every triangle translates from one through zero; require it to see both colors at all nine quotient phases.

The pure triangles give three disjoint triples inside each nine-bit row. Consequently there are at least 24 red slots, and among assignments with at most 25, there can be at most one two-red pure triangle in the quotient. Exhaustive propagation and binary branching reject 24 and find the following 25-slot palettes (each slot lifts to nine physical red edges):

| Form labels | Labeled palettes |
|---|---:|
| 4, 37 | 72 |
| 4, 47 | 18 |
| 5, 37 | 18 |
| 13, 28 | 18 |
| 16, 28 | 72 |
| 16, 29 | 18 |

No physical palette is counted twice: if it were invariant under two distinct index-nine kernels, it would be invariant under their sum, of index at most three. A coloring with such invariance would require a single form avoiding every step, impossible in this linear orbit. Nor can such a palette have fewer phases. By direction, the lone extra pure red slot occurs only at labels 1,3,10,27, each in exactly 54 palettes. A sample on forms `4,37`, in direction order, is:

    101000100
    101001100
    000110010
    101000010
    010011000
    000011100
    110000010
    100100001

## Single-form test

A row factors through one linear form on the original four coordinates iff it is invariant under some nonzero translation of the two-dimensional quotient. In one direction this follows because invariance already includes the period kernel, so any linear one-form with a nonconstant row must vanish on that kernel. Conversely, a nonzero quotient period supplies a one-dimensional kernel for a quotient form. Each nontrivial line has one of the representatives 1,3,4,5, and testing those four shifts on every row gives no invariance in all 216 palettes. Thus trading 243 reds for the nine-phase optimum of 225 does not merely require one direction to combine the two readings. Every direction does.

## Exact replay

Assignments use one for an assigned red, two for an assigned blue, and zero for an unset slot. The propagation fixes the third color of any triangle that has two equal assigned colors. Once one pure triangle already has two assigned reds, every other pure triangle with one red can receive only blue on its unset slots. Both operations are forced, and both alternatives are kept at each unforced slot. All output palettes are exact assignments; no continuous relaxation is used.

```js
const run=()=>{
const S=[1,3,4,9,10,27,30,37],C=Array.from({length:81},(_,x)=>[0,1,2,3].map(i=>Math.floor(x/3**i)%3)),id=x=>x.reduce((a,v,i)=>a+v*3**i,0),add=(x,y)=>id(C[x].map((v,i)=>(v+C[y][i])%3)),neg=x=>id(C[x].map(v=>(3-v)%3)),dot=(x,y)=>C[x].reduce((a,v,i)=>a+v*C[y][i],0)%3;
const B=S.flatMap(s=>[s,neg(s)]),F=new Set(B),T=[];
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){const x=B[i],y=B[j];if(F.has(add(y,neg(x))))T.push([0,x,y]);}
function fedge(x,y){const d=add(y,neg(x)),i=S.indexOf(d);return i>=0?[i,x]:[S.indexOf(neg(d)),y];}
const T0=T.map(([x,y,z])=>[fedge(x,y),fedge(x,z),fedge(y,z)]);

function opt(i,j){
 const q=C.map((_,x)=>dot(i,x)+3*dot(j,x));if(S.some(x=>!q[x]))return null;
 const ad=(a,b)=>(a%3+b%3)%3+3*((((a/3)|0)+((b/3)|0))%3);
 const V=Array.from({length:9},(_,i)=>i);
 const mk=Q=>[...new Set(Q.flatMap(t=>V.map(p=>t.map(([d,x])=>d*9+ad(p,q[x])).sort((a,b)=>a-b).join(","))))].map(s=>s.split(",").map(Number));
 const P=mk(T0.filter(t=>t.every(x=>x[0]===t[0][0]))),M=mk(T0.filter(t=>!t.every(x=>x[0]===t[0][0]))),Z=P.concat(M);
 let calls=0,counted=0,types=Array(8).fill(0),witnesses=[],sample=null;function dfs(a,e){calls++;
 let ch=true,sel=-1;while(ch){ch=false;sel=-1;let hi=-1,count=0;let U=[];
 for(let j=0;j<Z.length;j++){const [x,y,z]=Z[j];const n=(a[x]===1)+(a[y]===1)+(a[z]===1), m=(a[x]===2)+(a[y]===2)+(a[z]===2);
 if(n===3||m===3)return null;if(j<P.length&&n===2)count++;
 if(m+n===2&&m*n===0){a[!a[x]?x:!a[y]?y:z]=n?2:1;ch=true;}
 else if(m+n<3&&m*n===0){const score=5*(m+n)+(j>=P.length);if(score>hi){hi=score;sel=!a[x]?x:!a[y]?y:z;}}
 if(j<P.length&&n===1&&m+n<3){if(!a[x])U.push(x);if(!a[y])U.push(y);if(!a[z])U.push(z);}}
 if(count>e)return null;if(count===e)for(const i of U)if(!a[i]){a[i]=2;ch=true;}
 }
 if(sel<0){const j=a.findIndex(x=>!x);if(j<0){const r=a.map(x=>x===1?1:0).join("");sample??=r;if((r.match(/1/g)||[]).length!==25)throw Error("not optimal");counted++;witnesses.push(r);for(let j=0;j<8;j++)if((r.slice(9*j,9*j+9).match(/1/g)||[]).length===4)types[j]++;return null;}sel=j;}
 for(const t of [1,2]){const b=a.slice();b[sel]=t;const w=dfs(b,e);if(w)return w;}return null;
 }dfs(Array(72).fill(0),1);return {i,j,calls,counted,types,sample,witnesses};
}
const seen=new Set(),out=[];let checks=0,best=3;
for(let i=1;i<81;i++)if(i<neg(i))for(let j=i+1;j<81;j++)if(j<neg(j)){
 const K=[i,j,add(i,j),add(i,neg(j))].map(x=>Math.min(x,neg(x))).sort((a,b)=>a-b).join(",");
 if(seen.has(K))continue;seen.add(K);const v=opt(i,j);
 if(v){checks++;out.push(v);if(v.w&&v.e<best)best=v.e;}
}

function add9(a,b){return (a%3+b%3)%3+3*((((a/3)|0)+((b/3)|0))%3);}
const rows=[],counts=Array(8).fill(0);
let total=0;
for(const {i,j,counted,witnesses,types,calls} of out){
 if(!counted)continue;
 rows.push([i,j,counted]);
 total+=counted;types.forEach((x,k)=>counts[k]+=x);
 for(const w of witnesses)for(const s of w.match(/.{9}/g)){
   if([1,3,4,5].some(d=>[...s].every((x,k)=>s[add9(k,d)]===x)))throw Error("single-form row");
 }
}
const calls=out.reduce((a,x)=>a+x.calls,0);
if(seen.size!==130||checks!==50||total!==216||
 counts.join(",")!=="54,54,0,0,54,54,0,0"||rows.length!==6)
 throw Error("census");
return {planes:seen.size,checks,calls,total,rows,counts};

};
console.log(run());
```
