# The 31–37–67 avoidance window stays sharp at all higher precisions

Extend the [sharp three-square avoidance result](https://github.com/eliottcassidy2000/math/blob/6e7dbf83352933e16d7dd2b66f6928078b22b29d/research/erdos-chan-pak-sharp-31-37-67-joint-avoidance-windows.md). Let e31,e37,e67≥2. A time is bad if at least one named skew clock vanishes modulo at least one of these prime powers. Then **four consecutive times are necessary and sufficient** to guarantee a good time, at every such precision tuple. In the common period, the exact number of starts of three consecutive bad times is
```
27 + 37^(e37−1)  if e67=2;
27                if e67≥3.
```
In particular raising only the 67 precision one step changes the count from 64 to 27 at e37=2. This is local divisibility of the three clocks, not a primality assertion.

## Square-window transport

Track each prime's three-bit mask, with bit j meaning some skew clock vanishes at slot j (j=0,1,2), and keep which clock supplies the bit. Let T_p=m_p p^(e_p−1), with m=(331,469,1519). Throughout this quadrant the period gcds are gcd(T31,T37)=1, gcd(T31,T67)=31, gcd(T37,T67)=469. A lift of a local phase preserves its residue modulo each relevant gcd. The first-order return matrix at each p gives a simple root for every phase that survives the square test: its derivative bit is a unit. Thus each surviving named square phase has exactly one lift at each higher precision. The local return congruence and first derivative check in the code below suffice for this rule.

The exact square-level CRT tally by (31-mask,37-mask,67-mask), with masks written as integers, is
```
(2,4,1): 6    (2,1,4): 6    (4,1,2): 7    (4,2,1): 5
(1,4,2): 2    (1,2,4): 1    (2,0,5): 37.
```
Each of the first six groups assigns exactly one different slot to each prime and exactly one named clock to each assigned slot. Therefore each of their 27 square-level starts lifts to exactly one start at every precision tuple. The last mask has no 37 condition: all 37 starts arise from free choices of the last 37 digit once the phase modulo 469 is fixed. The necessary 67 double-hit in this mask belongs in both slots to II, at local starting index r=s−2=33135 modulo 101773. Its two simple roots have different third digits (see the no-common-lift assertion in the replay). Hence the last mask dies entirely at e67≥3. If e67 stays 2, the 31 slot lifts uniquely, while the 37 digit remains free at every level, giving 37^(e37−1) starts. Four-slot sufficiency follows by reducing to the established square case.

## Reproducible local masks

```js
const P=[31,37,67], M=[331,469,1519];
const seeds=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
const step=([x,y,z],q)=>[y,z,(x+y+z)%q];
const local=P.map((p,i)=>{
 let w=seeds.map(v=>v.map(x=>x%(p*p))), n=M[i]*p, rows=[];
 const before=JSON.stringify(w);
 for(let r=0;r<n;r++){
  rows.push(w.map(v=>v[0]===0));
  w=w.map(v=>step(v,p*p));
 }
 if(JSON.stringify(w)!==before)throw Error("period");
 const masks=rows.map((_,r)=>[0,1,2].reduce((a,j)=>a+(+rows[(r+j)%n].some(Boolean)<<j),0));
 return {rows,masks,n};
});
const banks=local.slice(0,2).map(({masks},i)=>{
 const g=[31,469][i], bank=Array.from({length:g},()=>Array.from({length:8},()=>[]));
 masks.forEach((m,r)=>bank[r%g][m].push(r));
 return bank;
});
const counts={};const pairs=new Set();
for(let z=0;z<local[2].n;z++)for(let u=0;u<8;u++)for(let v=0;v<8;v++){
 const w=local[2].masks[z]; if((u|v|w)!==7)continue;
 const X=banks[0][z%31][u],Y=banks[1][z%469][v];
 if(!X.length||!Y.length)continue;
 const k=[u,v,w];counts[k]=(counts[k]||0)+X.length*Y.length;
 if(k.join()==="2,0,5"){
  if(X.length!==1||Y.length!==37)throw Error("fiber");
  if(String(local[2].rows[z])!=="true,false,false"||String(local[2].rows[(z+2)%local[2].n])!=="true,false,false")throw Error("II");
  pairs.add(z);
 }else for(const [i,X0,m] of [[0,X,u],[1,Y,v],[2,[z],w]]){
  const j=Math.log2(m);if(!Number.isInteger(j))throw Error("single slot");
  if(X0.some(r=>local[i].rows[(r+j)%local[i].n].filter(Boolean).length!==1))throw Error("clock");
 }
}
const wanted={"2,4,1":6,"2,1,4":6,"4,1,2":7,"4,2,1":5,"1,4,2":2,"1,2,4":1,"2,0,5":37};
if(Object.keys(counts).length!==7||Object.entries(wanted).some(([k,n])=>counts[k]!==n)||String([...pairs])!=="33135")throw Error("mask");

// First normalized derivative of every surviving named root.
for(const [i,p] of P.entries()){
 const q=p*p, m=M[i], n=local[i].n;
 let w=seeds.map(v=>v.map(x=>x%q)), w2=w;
 for(let r=0;r<m;r++)w2=w2.map(v=>step(v,q));
 for(let r=0;r<n;r++){
  for(let j=0;j<3;j++)if(local[i].rows[r][j]&&w2[j][0]%q===0)throw Error("singular lift");
  w=w.map(v=>step(v,q));w2=w2.map(v=>step(v,q));
 }
}
// Walk only one local cube period, checking the fiber over the one double hit.
const p=67, q=p**3, t=local[2].n;let w=seeds[0].map(x=>x%q), digits=[[],[]];
for(let r=0;r<t*p;r++){
 const a=r%t;if(w[0]===0&&(a===33135||a===33137))digits[a===33135?0:1].push(Math.floor(r/t));
 w=step(w,q);
}
if(digits.some(x=>x.length!==1)||digits[0][0]===digits[1][0])throw Error("double hit must split");
```
