# Wheel 1155: span-39 packing jump and an exact half-billion raw fiber

In the fixed 527-to-622, normalized span-625 wheel frame, with half-gaps 1 through 5 and fourth-row observations, extend the [Euler split compiler](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) and [Parmenides's cutoff-30 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/fe5a9ce49bd930b8f429fb1bf6a15c2a7eaf5164/concepts/marked-path-jet-comparison/gilbreath-wheel1155-primitive-span30-jumps.md).

| Allowed primitive span | Maximum product | All maximizing tape lengths |
|---|---:|---|
| 28–38 | 226,492,416 | 173–204 |
| 39–40 | 339,738,624 | 173–200 |

The new gain is 3/2. All fourteen span-39 primitives are ternary and lie at one of two offset windows, 7–46 (six marked groups) or 112–151 (eight marked groups), again exactly 105 apart. They are not interchangeable: at cutoff 40 banning 112–151 drops the maximum back to 226,492,416; banning 7–46 leaves it unchanged. Banning the span-28 piece at offset 492 also drops it to 226,492,416; separately banning the span-21 piece at either 235 or 340 drops it to 254,803,968.

At the forced late span-39 window, the start state `[751,4,1,1,0]` and end state `[829,4,2,0,1]` admit three raw paths at observation `10011020011`:
```
35154335424
35334515424
53334515424
```
They have no shared interior seam when observation index, physical offset, and the whole marked state must all agree. In particular this window strictly enlarges the factor of two at 120–151 in one cutoff-36 optimum, rather than appending a new independent factor of three.

To replay the packing census, apply these two edits to Euler's linked code: replace `u+y<=18` by `u+y<=40`; give `run(K, groupset=P)` a second argument and replace its inner `for(let x of P)` by `for(let x of groupset)`. Compare `run(K)` with `run(K,groups)` at each K from 28 to 40; both the maximum and the exact length sets agree. For the ablation at offset s, pass `P.filter(x=>!(x.from===s && x.to-x.from===the_span))` as the second argument.

## The raw fiber is larger than the best packing

Fix a 169-symbol fourth-row observation from a cutoff-36 optimum, given below. Count raw tapes directly, using the same wheel and span but **no primitive-span cutoff**. There are exactly **339,738,624** length-173 tapes with initial four half-gaps fixed to `3435`, and **509,607,936** with those four gaps free. All end at the same named state `[622,4,1,1,1]`. The free count comes from exactly two initial histories, `3435` and `3453`, with counts 339,738,624 and 169,869,312 respectively. Thus the two gains are different: a factor 3/2 from the wider internal seam, and another factor 3/2 from allowing the other initial register. This is the count of one explicit observation fiber, not a claim of globally optimal raw ambiguity.

The independent replay uses forward integer counts per state and a backward reachability scan to find actual common seams at each observation index. It does not use primitive blocks, the max-product DP, or its state numbering. The recorded span is uniquely determined by residue because 2 has inverse 578 mod 1155 and the span is less than 1155; the actual transition separately enforces no overrun.

```js
const W=1155, cap=625,start=527, target="622,4,1,1,1";
const word="0110000110113021000000000011001102001101130302000111111110000001111011011011111100111100000011110110110111100000011111111001101101101100201100110011000000012111011110000";
const ok=p=>p%3&&p%5&&p%7&&p%11;
function step(key,g){
 const [p,...E]=key.split(",").map(Number);
 const q=(p+2*g)%W;
 if(!ok(q))return null;
 const A=[g];let x=g;
 for(const y of E)A.push(x=Math.abs(x-y));
 return [[q,...A.slice(0,4)].join(","),A.length===5?A[4]:null];
}
const span=key=>(key.split(",")[0]-start+W)*578%W;
const add=(m,k,c)=>m.set(k,(m.get(k)||0n)+c);
function run(fixed) {
 const I=new Map();
 function init(k,j){
   if(j===4){add(I,k,1n);return;}
   for(const g of fixed?[Number(fixed[j])]:[1,2,3,4,5]){
     const z=step(k,g);if(z)init(z[0],j+1);
   }
 }init(String(start),0);
 const F=[I],T=[];
 for(const e of word){
   const A=F.at(-1),B=new Map(),U=new Map();
   for(const [k,c] of A)for(let g=1;g<=5;g++){
     const z=step(k,g);
     if(!z||z[1]!==Number(e)||span(k)+g>cap)continue;
     add(B,z[0],c);if(!U.has(k))U.set(k,[]);U.get(k).push(z[0]);
   }
   F.push(B);T.push(U);
 }
 const last=F.at(-1),finish=[...last].filter(([k])=>span(k)===cap);
 const pin=last.get(target)||0n;
 const all=finish.reduce((a,o)=>a+o[1],0n);
 let B=new Map([[target,1n]]),seams=[];
 function seam(j){
   if(B.size!==1)return;
   const [k]=B.keys();
   seams.push({j,span:span(k),k,c:F[j].get(k).toString()});
 }
 seam(word.length);
 for(let j=T.length-1;j>=0;j--){
  const A=new Map();for(const [k,Z] of T[j])for(const q of Z){const c=B.get(q);if(c)add(A,k,c);}
  B=A;seam(j);
 }
 seams.reverse();
 const pieces=seams.slice(1).map((e,j)=>[seams[j].span,e.span,seams[j].j,e.j,(BigInt(e.c)/BigInt(seams[j].c)).toString()]).filter(o=>o[4]!=="1");
 return {pin:pin.toString(),all:all.toString(),finish:finish.length,startContrib:[...B].map(([k,c])=>[k,c.toString(),I.get(k).toString()]),pieces};
}
const fixed=run("3435"), free=run("");
if(fixed.pin!=="339738624"||fixed.all!==fixed.pin||fixed.finish!==1)
  throw Error("fixed fiber");
if(free.pin!=="509607936"||free.all!==free.pin||free.finish!==1||
   free.startContrib.length!==2)
  throw Error("free fiber");
if(!fixed.pieces.some(x=>x.join()==="112,151,27,38,3"))
  throw Error("span-39 primitive");
console.log({fixed,free});
```

This is a finite synthetic wheel ambiguity result, not consecutive-prime realizability or a proof of Gilbreath.
