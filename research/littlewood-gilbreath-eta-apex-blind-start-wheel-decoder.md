# The eta apex separates the 3/4 gap budget even with the prime start hidden

The [known-start result](https://github.com/eliottcassidy2000/math/blob/44271f54bf31fd602f9c450989dfa32acd360dfa/research/gilbreath-eta-curvature-recovers-eleven-site-budget-past-raw-cutoff.md) leaves the eleven-site eta apex ambiguous if one compares just formal tapes. Give the observer **only the exact apex**, not the start or its residue, but promise the block consists of the eleven marked primes of one of the same ten templates and starts at P>171. Then the apex alone separates three long gaps from four. Primality is used only at 5 and 7 after making the template menu: in the proof it suffices that the eleven sites are 5/7-units.

At large P the scaled apex is affine. The two three-gap words have 24-scaled apex values 12P−1836 and 12P−1260. The eight four-gap words give six lines of slope 12, with intercepts −1404,−1404,−1836,−1332,−1188,−1044, and constants 216,72. The constants cannot match an opposite-budget line at P>171. Each possible line/line equality forces a fixed translation h between the two starts. In the table, h means P_four−P_three; every listed prime provides a wheel obstruction (the table records one such prime):

| 3-gap word | 4-gap word | h | obstructing prime |
|---:|---:|---:|---:|
|70|141|−36|5|
|70|177|−36|5|
|70|547|0|5|
|70|564|−42|5|
|70|708|−54|7|
|70|785|−66|5|
|392|141|−12|5|
|392|177|−12|5|
|392|547|48|5|
|392|564|6|7|
|392|708|−6|5|
|392|785|−18|5|

For a prime in that column, no residue r has both r+offset lists and r+h+offsets coprime to it. The decoder can subtract each candidate intercept, divide by 12, and test the resulting candidate start against the wheel; the constant cases are already distinguished. This is an identification of the **budget**, not of the eleven primes, and does not assume any template is realized consecutively.

## Fixed read banks with hidden start

The same computation applies jointly to a bank: every equality with positive slopes requires the *same* h, while equal constant coordinates are always common. Below, the wheel includes primes through 19 for the full distance calculation. An impossible entry means no fixed bank within the stated model at that cutoff. Lower bounds for this table concern the exact **wheel model**, not a conjecture of prime realization; upper bounds transfer to actual primes.

| Earliest allowed depth | Formal starts: clean / 1 erasure / 1 wrong | Wheel starts: clean / 1 erasure / 1 wrong |
|---:|:---|:---|
|8|2 / 4 / 5|1 / 2 / 4|
|9|impossible / impossible / impossible|1 / 3 / impossible|
|10|impossible / impossible / impossible|1 / impossible / impossible|

To compute the agreement masks, allow each start to move independently above 171. Discard a shift when its two templates cannot simultaneously pass the wheel: common allowance at every local prime is necessary and sufficient by CRT, so arbitrarily large starts realize the resulting wheel agreement patterns. Unforced agreement on constants is realizable by picking a difference not on the finite shift list. Every line/constant meeting is excluded by the 171 threshold in the rows under study. Search banks for inter-budget Hamming distance at least 1, 2, 3 for the respective fault columns. Compare the [twelve-site wheel phase classification](https://github.com/eliottcassidy2000/math/blob/d476da250e14194c366c4c68c5546429a5706032/research/gilbreath-four-exception-prefix-mod35-and-eta-apex-classification.md), which supplies a start residue directly; no such input residue is supplied here.

```js
const T=[];
for(let m=0;m<1024;m++){
 const b=m.toString(2).replaceAll("0","").length;if(b>4)continue;
 const x=[0];for(let i=0;i<10;i++)x.push(x.at(-1)+6+6*(m>>i&1));
 if([5,7,11,13,17,19].every(p=>new Set(x.map(s=>s%p)).size<p))T.push({m,b,x});
}
let signThreshold=0, aliasThreshold=0;
for(const w of T){
 const L=w.x.map(x=>[x,x*x]);w.rows=[L];
 for(let d=1;d<=10;d++){
  const A=w.rows.at(-1);
  w.rows.push(A.slice(1).map(([a,b],i)=>{
   a-=A[i][0];b-=A[i][1];if(a)signThreshold=Math.max(signThreshold,-b/(2*a));
   return a<0||(!a&&b<0)?[-a,-b]:[a,b];
  }));
 }
}

const out=[];
for(let t=6;t<=10;t++){
 const v=T.map(w=>w.rows.slice(t).flat()),n=v[0].length,C=[];
 let wheelHits=[];
 const wheel=[5,7,11,13,17,19];
 function wheelShift(w1,w2,d){
  return [2,3,...wheel].every(p=>{
    for(let r=0;r<p;r++)if(w1.x.every(x=>(r+x)%p!==0)&&w2.x.every(x=>((r+d+x)%p+p)%p!==0))return true;return false;});
 }
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++)if(T[i].b!==T[j].b){
  let base=0;const M=new Map();for(let k=0;k<n;k++){const [a,b]=v[i][k],[c,d]=v[j][k];if(!a&&!c){if(b===d)base|=1<<k;continue;}if(a===6&&c===6){const h=(b-d)/12;if(Number.isInteger(h))M.set(h,(M.get(h)||0)|(1<<k));continue;}if(a!==0&&c!==0)throw Error('slope');if((a?(d-b)/(2*a):(b-d)/(2*c))>171)throw Error('line vs const threshold');}
  C.push([base,...Array.from(M,([h,x])=>base|x)]);
  wheelHits.push([base,...Array.from(M,([h,x])=>wheelShift(T[i],T[j],h)?base|x:base)]);
 }
 const pop=b=>b.toString(2).replace(/0/g,'').length;const hist=(pairs)=>{const result=[];for(let d=1;d<=3;d++){let min=Infinity,pick=[];for(let s=1;s<1<<n;s++)if(pairs.every(x=>x.every(q=>pop(s&~q)>=d))){const p=pop(s);if(p<min){min=p;pick=[];}if(p===min)pick.push(s);}result.push([Number.isFinite(min)?min:null,pick]);}return result;};
 out.push({depth:t,bare:hist(C),wheel:hist(wheelHits),size:n});
}

const expected=[[[2,4,5],[1,2,4]],[[null,null,null],[1,3,null]],[[null,null,null],[1,null,null]]];
const actual=out.slice(2).map(x=>[x.bare.map(y=>y[0]),x.wheel.map(y=>y[0])]);
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error(JSON.stringify(actual));
console.log(actual);
```
