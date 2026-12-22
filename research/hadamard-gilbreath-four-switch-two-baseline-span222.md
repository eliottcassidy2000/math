# Two baselines shorten the depth-ten four-switch chart to span 222

The [common-palette minimum](https://github.com/eliottcassidy2000/math/blob/9e1dc6b13fe967b453c8de531b4c45e6bdf47dbb/research/fermat-gilbreath-four-switch-minimum-depth-and-span.md) is 342. Use the same matching at gap pairs starting at 0,2,7,9, but let the first two swaps use (A,A+D), the last two (B,B+D), and join by three fixed gaps (x,y,z). The bridge conditions are
`B=A mod D, x in {A,A+D}, z in {B,B+D}, y in {x-D,x,x+D} with y>0 and |y-z|<=D`.
All entries are positive even integers. Then the first absolute-difference row has only 0 and D for every switch word. Its subsequent evolution is XOR after division by D. The depth-ten apex divided by D equals the Pascal parity on the original gaps after subtracting A and dividing by D (binary signs do not matter). Lucas support is {0,2,8,10}; each of the four swaps toggles one such position. The baseline offset therefore supplies only a common constant and cannot obscure a switch.

Within this bridge class, the exact least **common-wheel** span is 222. The only minimizers are the following two directed charts:

* D=6, A=12, B=24 and bridge (12,18,24). Common phases modulo 30030: 3499,5809,8119,23519,25829,28139.
* Its reversal, D=6, A=24, B=12 and bridge (24,18,12). Phases: 1669,3979,6289,21689,23999,26309.

The sixteen words have apices zero and six by parity. Each chart uses sixteen distinct potential prime positions; primes >=17 cannot make their union inadmissible. In either chart the eight even words and eight odd words give identical joint marginals on any three gap reads. Simultaneous primality is not inferred from the wheel.

## Complete span certificate

The span formula is 4(A+B+D)+x+y+z, so rectangle bounds below cannot omit a chart at span <=222. The finite loop visits 1745 candidates, of which exactly the two above survive the common wheel.
```js
function gaps(A,B,D,x,y,z,w){
 const b=(j)=>w>>j&1;
 return [A+D*b(0),A+D*(1-b(0)),A+D*b(1),A+D*(1-b(1)),x,y,z,
         B+D*b(2),B+D*(1-b(2)),B+D*b(3),B+D*(1-b(3))];
}
let total=0, wins=[];
for(let D=2;4*D<222;D+=2)
for(let A=2;4*(A+D)<222;A+=2)
for(let B=2;4*(A+B+D)<222;B+=2){
 if((B-A)%D)continue;
 for(const x of [A,A+D])for(const z of [B,B+D])
 for(let y=x-D;y<=x+D;y+=D){
  const span=4*(A+B+D)+x+y+z;
  if(y<2||Math.abs(y-z)>D||span>222)continue;
  total++;
  const S=new Set([0]);
  for(let w=0;w<16;w++){let u=0;for(const q of gaps(A,B,D,x,y,z,w))S.add(u+=q);}
  if([2,3,5,7,11,13].every(p=>new Set([...S].map(t=>t%p)).size<p))
    wins.push([span,D,A,B,x,y,z]);
 }
}
if(total!==1745||JSON.stringify(wins)!==JSON.stringify([[222,6,12,24,12,18,24],[222,6,24,12,24,18,12]]))throw Error([total,wins]);
```