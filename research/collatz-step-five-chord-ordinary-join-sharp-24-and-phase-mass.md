# Step-five ordinary joins on the same chord lift: sharp budget 24

At the [first live depth-64 square chord](./collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md), forget the extra requirement that the fresh smaller rival be square, but keep the raw chord square. The shortest length is **24 inverses**, versus [29 when the rival must also be square](./collatz-step-five-sharp-29-double-square-every-dyadic-class.md). This is sharp on every prescribed depth-64 dyadic class, in the sense that infinitely many chord lifts on that class admit the receipt. The ordinary bank does **not** cover all chord lifts.

For unmarked chords the first ordinary fresh word has length **22** and gives rival (131072n−41979)/177147 when n≡105180 mod 177147. That seed phase gives a nonsquare chord already mod 3. At length **24** the first ordinary word on a square chord, read backwards, is `000010101010111111111111`. Its source is
```
(524288n+5135)/531441,      n≡211745 mod 531441.
```
For chord root q with q²=(113n+85)/32, this corresponds to q≡±58321 mod 531441. This requirement is on the very same q as the dyadic condition and the chord root ±18 mod 113. CRT gives infinitely many lifts in every depth-64 class. The word starts with even inversion, so its final forward edge differs from the original odd incoming edge.

## Exact phase mass

At budgets 24–26 the source covers 2/531441 of the original chord-root ternary phases; at 27–29 the union covers 14/1594323, and at 30–32 it covers 194/14348907. These are exact Haar fractions on q∈Z₃ and also residue-class fractions among the integer chord roots of every fixed dyadic class. They do not measure density among all seeds.

For a reverse word of length L and s odd moves, write the source as (81·2^L n+B)/(32·3^s). If s≤4 no fresh contracting receipt is possible: the first even inverse implies L≥s+1; the only equal-slope case L=5,s=4 has unfavorable carry. If s>4 a successful word fixes one class n≡r mod 3^(s−4). Convert it to one square congruence q²≡(113r+85)/32 on the marked root. The census unions nested 3-adic cylinders in n before counting roots (for unit part square and valuation 2v, the square congruence has 2·3^v roots). Finite-only expanding words cannot matter here: the maximum of the associated seed cutoff through L=32 is below 4,505,455, far below the least positive depth-64 representative. For integral inverse words positivity follows from a positive landing; contracting inequalities also hold at all these seed heights via the elementary carry bound.

```js
const data=(()=>{
function run(H,mode){
 const P=Array.from({length:H+5},(_,i)=>3n**BigInt(i)), Q=P.map((_,i)=>2n**BigInt(i));
 function inv(a,m){let x=m,y=a%m,l=0n,h=1n;while(y){const q=x/y;[x,y]=[y,x%y];[l,h]=[h,l-q*h];}return (l%m+m)%m;}
 const I=Q.slice(0,H+1).map(a=>P.slice(0,H+1).map(m=>m===1n?0n:inv(a,m)));
 const lists=Array.from({length:H+1},()=>new Map);let count=0;
 function visit(n,s,B,w){
  count++;const A=Q[n]*81n,D=32n*P[s];
  if(Q[H]*81n>32n*P[s+H-n]||B%P[Math.min(s,4)])return;
  if(s>4&&(A<D||(A===D&&B<0n))){
   const k=s-4,m=P[k],r=(((-B/P[4])*I[n][k])%m+m)%m;
   let v=mode==="chord"? ((113n*r+85n)*I[5][k])%m:r, valid=true,weight=1n;
   if(mode==="chord"){
    let j=0,z=v;while(j<k&&z%3n===0n){j++;z/=3n;}
    valid=j===k||(!(j%2)&&z%3n===1n);
    weight=j===k?P[Math.floor(k/2)]:2n*P[Math.floor(j/2)];
   }
   if(valid){const id=k+":"+r;if(!lists[n].has(id))lists[n].set(id,{k,r:r.toString(),w,weight:weight.toString()});}
  }
  if(n===H)return;
  visit(n+1,s,2n*B,w+"0");
  visit(n+1,s+1,2n*B-32n*P[s],w+"1");
 }
 visit(1,0,170n,"0");
 let disjoint=[],all=[];for(let L=1;L<=H;L++)if(lists[L].size){
  let current=[...disjoint,...lists[L].values()].sort((x,y)=>x.k-y.k),d=[];
  for(const a of current){const r=BigInt(a.r);if(!d.some(b=>r%P[b.k]===BigInt(b.r)))d.push(a);}
  disjoint=d;let k=Math.max(...d.map(a=>a.k));let v=d.reduce((q,a)=>q+BigInt(a.weight)*P[k-a.k],0n),den=P[k];
  while(v%3n===0n){v/=3n;den/=3n;}
  all.push([L,lists[L].size,d.length,v.toString()+"/"+den.toString(),lists[L].size<6?[...lists[L].values()]:[]]);
 }
 return {mode,count,all};
}
return [run(32,"all"),run(32,"chord")];
})();
if(data[0].all[0][0]!==22||data[1].all[0][0]!==24||data[1].all.at(-1)[3]!=="194/14348907")throw Error(JSON.stringify(data));
console.log(data);
```
This counts only fresh arms into the fifth landing; no conclusion is made about the other landings or eventual convergence.
