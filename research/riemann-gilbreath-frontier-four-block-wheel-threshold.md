# Four width-46 frontier blocks: triplewise tests attain the joint minimum

Extend [Littlewood's three-block wheel search](littlewood-gilbreath-three-frontier-blocks-hypergraph-gate.md), retaining only the original two span-292 tapes and their reversals, not the span-294 rival. For four starts the exact minima of first-to-last distance are:

| Tests imposed | Minimum | Configurations at the minimum |
|---|---:|---:|
| All six pairs | 271,727,115,660 | 8 |
| All four triples | 1,782,958,217,040 | 8 |
| Whole quadruple | 1,782,958,217,040 | 8 |

Every minimum pairwise configuration is blocked jointly by 41, 43, 53 and 59. At the joint minimum the forward offsets are 0, 909549630990, 1203362940780, 1782958217040; the first and third tapes must be A (offset 78), and the second and fourth can independently be A or B (offset 82). The four reflected configurations complete the list. All eight minimizers of the triplewise test pass the entire wheel, which is not an assertion that triplewise checks suffice away from the minimum. These are necessary for actual occurrences with first start greater than 181. No simultaneous occurrence is asserted.

Each tape fixes its orientation's start modulo 223092870. Enumerate positive offsets up to the attained bound in that class and discard every offset whose pair with the first block covers a residue wheel. For each first type the resulting lists have lengths 138,113,144,121. Test all distinct increasing triples of offsets from each list. In joint mode an anchored triple must already pass; in triplewise mode also test the sole triple omitting the first block. Only primes at most 188 can be filled by at most 188 marked sites. In pairwise mode all pairs not involving the first block are checked separately. Sorting by last offset and processing every tie at the optimum makes each threshold exhaustive. Exact arithmetic uses BigInt residue masks.

```js
const solve=(cap,mode)=>{
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],B=A.map(x=>x===78?82:x),rev=a=>a.map(x=>292-x).reverse(),C=[A,B,rev(A),rev(B)], M=223092870,C0=[148333291,148333291,74759287,74759287];
const P=Array.from({length:187},(_,i)=>i+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
const F=P.map(p=>(1n<<BigInt(p))-1n),H=P.map(p=>C.map(O=>Array.from({length:p},(_,h)=>O.reduce((b,o)=>b|(1n<<BigInt((o+h)%p)),0n))));
function blocks(i,path){return P.filter((p,t)=>{let mask=H[t][i][0];for(const x of path)mask|=H[t][x.j][x.h%p];return mask===F[t]});}
const list=C.map(()=>[]);for(let i=0;i<4;i++)for(let j=0;j<4;j++){const o=(C0[j]-C0[i]+M)%M;for(let h=o||M;h<=cap;h+=M)if(!blocks(i,[{j,h}]).length)list[i].push({j,h});}
let best=cap+1,S=[],tested=0;
for(let i=0;i<4;i++){const L=list[i].sort((a,b)=>a.h-b.h);for(let d=0;d<L.length&&L[d].h<=best;d++){const D=L[d],previous=L.slice(0,d).filter(x=>x.h<D.h && !blocks(i,[x,D]).length);for(let b=0;b<previous.length;b++) for(let a=0;a<b;a++){const X=previous[a],Y=previous[b];if(X.h===Y.h||blocks(i,[X,Y]).length)continue;
if(mode==="triple"&&blocks(X.j,[{j:Y.j,h:Y.h-X.h},{j:D.j,h:D.h-X.h}]).length)continue;
tested++;const bad=blocks(i,[X,Y,D]);if(mode==="full"&&bad.length)continue;
if(D.h<best){best=D.h;S=[]}S.push({i, X,Y,D,bad});}}}return {best,S,tested,sizes:list.map(x=>x.length)};};
const pairSolver=eval(solve.toString().replace("!blocks(i,[x,D]).length","!blocks(x.j,[{j:D.j,h:D.h-x.h}]).length").replace("blocks(i,[X,Y]).length","blocks(X.j,[{j:Y.j,h:Y.h-X.h}]).length"));
const cap=1782958217040;
for (const [f,mode,min] of [[pairSolver,"pair",271727115660],[solve,"triple",cap],[solve,"full",cap]]) {
 const r=f(cap,mode); if(r.best!==min||r.S.length!==8)throw Error(mode);console.log(mode,r);
}
```


## First genuine four-way obstruction

The first quartet that passes **all four triples** but fails jointly has span **1,901,793,142,746**. Exactly eight configurations tie and the sole blocking prime for each is 67. One example uses types A, reverse A, A, reverse A at offsets 0, 569036337366, 951044904810, 1901793142746. Modulo 67 the residues covered only by each successive block are respectively {21}, {54}, {23}, {1,56}, measured relative to the first start. Thus omitting any block reopens its own residue(s), whereas all four fill the wheel. The full triple tests also check all the other primes, not just 67.

Replay by replacing `if(mode==="triple"&&` in `solve` with `if((mode==="triple"||mode==="obstruction")&&`, and `if(mode==="full"&&bad.length)continue;` with `if((mode==="full"&&bad.length)||(mode==="obstruction"&&!bad.length))continue;`. Run mode `obstruction` at cap 1901793142746. The anchored pair lists have lengths 146,119,150,127; 16 tests pass all four triples in this cap, eight survive jointly and eight fail at 67. This is a genuine obstruction in the wheel model, not a candidate realization by consecutive primes.
