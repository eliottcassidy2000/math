# One mod-31 wall kills all eleven short square repairs

The [fourteen depth-64 whole-cylinder receipts first appearing at reverse length 15](https://github.com/eliottcassidy2000/math/blob/a00b43332b1f51175e0b961ef1632fd08b6ce493/research/fermat-collatz-length-15-square-veto-and-first-length-24-repair.md) have three known longer square repairs. What if the **same** seed must also give a square chord x+T^j(x) at the landing?

In the same whole-cylinder inverse-integrality model, through length 32 and at positive landing times 1,…,64 there are exactly **eleven** square-admitting words over the fourteen cylinders, on just the same three cylinders. All eleven land at **61**. None can have a square chord on that cylinder, even with another choice of incoming word: a single modulus **31** vetoes the chord independent of every lift and the incoming word. This does not exclude conditional inverse words requiring extra ternary digits for integrality, other forward times, or longer inverse words at other landings.

## The veto does not depend on a Pell phase

Write x=X+2^64 u with u≥0. The forward word of length 61 has 39 odd steps in each of the three cylinders. Thus the landing coefficient is 8·3^39, and the chord coefficient is 2^64+8·3^39. Both terms in that latter sum have opposite residues mod 31: 2^64≡16, 8·3^39≡15. The chord's constant residues are as follows:
```
X                    square-rival lengths   x+T^61(x) mod 31
12068975132907929595   30,31,31                29
12980778509520601083   27,28,29,30,32          12
13791270399842975739   24,26,29                21
```
All three residues are nonsquares mod 31. In fact 3³≡−4 mod 31 and 3¹⁵≡−1, so the wall is the vanishing of the affine slope of the chord, not a conflict between two locally passing square phases. There are two other independent exclusions, if the requested square mark is different: x+1≡12 mod 16 in all three cylinders, while the landing itself is 2 mod 3. Neither can be square, regardless of the rival choice. The rival alone remains genuinely square on the infinite progressions in the pinned source.

## Exact exhaustive replay

Use the pinned source's functions `run(H,R)` and `sr(y,a)`, omitting its final driver. The forward templates and whole-cylinder integrality are inherited from that replay. This scan no longer stops at the first repair, keeping every admissible inverse word. Freshness excludes the incoming edge at the first reverse step. The slope prune is safe: the smallest possible final slope after s additional steps is a·(2/3)^s. Use the pinned all-lift carry bound for reverse length at most 32 (an upslope could only win below 12,984,178 and a downslope wins above 842). Thus on these large least representatives the height test covers all valid lifts. Positive inverse source and the modular square test are then sufficient for infinitely many large lifts with a square rival.
```js
function scanAll(X,R){
 const Q=1n<<64n,p=[1n],q=[1n],rows=[];
 for(let i=0;i<R;i++){p.push(3n*p.at(-1));q.push(2n*q.at(-1));}
 let L=X,A=Q,last=-1;
 for(let t=1;t<=64;t++){
  last=Number(L&1n);L=last?(3n*L+1n)/2n:L/2n;A=last?3n*A/2n:A/2n;
  const go=(y,a,w)=>{
   let r=w.length;if(a*q[R-r]>Q*p[R-r])return;
   if(r&&a<=Q&&0n<y&&y<X&&sr(y,a))rows.push([t,w,String(y),String(a),String(L),String(A)]);
   if(r===R)return;
   if(r||last!==0)go(2n*y,2n*a,w+"0");
   if((r||last!==1)&&a%3n===0n&&y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,w+"1");
  };
  go(L,A,"");
 }return rows;
}

const a=run(64,15);
if(a.length!==14)throw Error("dyadic census");
let total=0;
const wires=new Map([
 ["12068975132907929595",["30,31,31",29n]],
 ["12980778509520601083",["27,28,29,30,32",12n]],
 ["13791270399842975739",["24,26,29",21n]]
]);
const sq=new Set(Array.from({length:31},(_,i)=>BigInt(i*i%31)));
for(const {x} of a){
 const rows=scanAll(x,32), expected=wires.get(String(x));
 if(!expected && rows.length)throw Error("unexpected square rival");
 if(!expected)continue;
 if(rows.map(r=>r[1].length).sort((a,b)=>a-b).join()!==expected[0])
   throw Error("missing or extra word");
 for(const [t,w,y,a,L,B] of rows){
   if(t!==61||(x+BigInt(L))%31n!==expected[1]||sq.has(expected[1])||
       ((1n<<64n)+BigInt(B))%31n!==0n||(x+1n)%16n!==12n||
       BigInt(L)%3n!==2n||BigInt(B)%3n!==0n)throw Error("common wall");
   total++;
 }
}
if(total!==11)throw Error(total);
console.log(total);
```
This is an example of the [same-address discipline](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): keep the original seed and forward landing fixed through the inverse comparison. The arithmetic mark here fails before any global Pell comparison is needed.
