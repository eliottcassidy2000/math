# Exact bottleneck for joining mixed extremal triangles

Use the ten templates and shared CRT wheel in the [mixed-spacing certificate](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4). The six cap-six/five-hot templates are family A, and the four cap-eight-or-nine/two-hot templates are family B.

**Exact threshold:** on the wheel through 23, any connector between two of these named templates has a half-gap at least **18** (physical gap at least **36**). Filling with every available site attains 18 for some allowed placements, including a mixed pair at the previously sharp end-to-start distance 2,319,598. No global restriction on the number of hot sites is needed. For genuine consecutive primes above 23 this gives the lower bound if both templates occur; the all-site connector only certifies wheel legality, not prime realization.

**Proof.** Enumerate each template's permitted absolute *start* positions modulo 111,546,435, taking the negative of an omitted offset residue at every prime. There are eight marked start states per family when counted with the template label. For each ordered state pair take the first lift of the second start strictly past the first end; the previous nonoverlap and spacing result handles the remaining cases. Longer lifts contain the same first connector and cannot decrease its largest forced gap. The optimal connector visits every legal wheel site between the endpoints: skipping sites only merges positive gaps. On a full period, list the wheel gaps of length at least 18. The maximum is 20, achieved 12 times. Testing which of these intervals are contained in each first connector gives:

| Ordered families | Largest half-gap 18 | Largest half-gap 20 |
|---|---:|---:|
| A → A | 1 | 63 |
| A → B | 4 | 60 |
| B → A | 4 | 60 |
| B → B | 8 | 56 |

The mixed witness uses types 2 and 8 (zero-based), with first end 105,795,856 and second start 108,115,454. Thus every genuine prime segment containing two of the named templates must contain a prime gap at least 36 between them. A uniform normalized-gap cap of 16 would exclude a second occurrence, regardless of which family comes first. This is a marked bridge result, not an outer boundary enclosing every Gilbreath defect.

```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const P=[3,5,7,11,13,17,19,23], M=P.reduce((a,b)=>a*b,1);
const S=W.map(w=>{const s=[0]; for(const g of w)s.push(s.at(-1)+1+Number(g));return s;});
const A=S.map(s=>{
 let R=[0],m=1;
 for(const p of P){const bad=new Set(s.map(x=>(p-x%p)%p));R=R.flatMap(r=>Array.from({length:p},(_,i)=>r+i*m).filter(x=>!bad.has(x%p)));m*=p;}
 return R;
});
const banned=new Uint8Array(Math.ceil(M/8));
for(const p of P)for(let x=0;x<M;x+=p)banned[x>>>3]|=1<<(x&7);
let first=-1,last=-1,B=[];
function keep(x,d){if(d>=18)B.push([x,d]);}
for(let x=0;x<M;x++)if(!((banned[x>>>3]>>(x&7))&1)){
 if(last<0)first=x;else keep(last,x-last);last=x;
}
keep(last,M+first-last);
if(Math.max(...B.map(x=>x[1]))!==20||B.filter(x=>x[1]===20).length!==12)throw Error("wheel max");
const hist=Array.from({length:4},()=>({})); let best;
for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)for(const x of A[i])for(let y of A[j]){
 const e=x+S[i].at(-1);while(y<=e)y+=M;
 const h=B.reduce((v,[s,g])=>{while(s<e)s+=M;return s+g<=y?Math.max(v,g):v;},0);
 if(h<18)throw Error("missing barrier");
 const k=2*(i>=6)+(j>=6);hist[k][h]=(hist[k][h]||0)+1;
 if(!best||h<best.h||(h===best.h&&y-e<best.span))best={i,j,x,y,h,e,span:y-e};
}
const target='[{"18":1,"20":63},{"18":4,"20":60},{"18":4,"20":60},{"18":8,"20":56}]';
if(JSON.stringify(hist)!==target||best.h!==18||best.span!==2319598)throw Error("bridge");
console.log({M,best,hist});
```
