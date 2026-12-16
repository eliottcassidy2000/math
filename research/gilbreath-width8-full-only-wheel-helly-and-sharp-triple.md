# Full-only width-eight continuations shift the first obstruction primes

Restrict the [common-prefix wheel problem](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) to **full** third masks. The first primes for minimal obstructions of arities 2 through 8 are, respectively,
```
                11, 13, 17, 19, 23, 23, 29.
```
These are local wheel thresholds; for the triple, one can require all three pairs to pass *every* wheel and still give the sharp physical minimum at the first obstructing prime 13. The unique minimizing parameters are C=580, K=10 and third letters (635,866,950). The largest gap is **10,080**, smaller than the mixed-mask 11-wheel triple's cap, even though the obstruction prime is larger.

The first two letters are 1 and 5 with alternating and full masks. The middle gap is 630, the final mark choices are 6,930, 9,240 and 10,080, and all three exceed twice the middle gap. The mod-13 hole sets are {7,8}, {2,8}, {2,7}. Every pair has its own private common hole, but the common intersection of the three is empty. All pairs also pass the other wheels.

## Replay

Use the first code block of the linked modular verifier, stopping just before its `const primes` driver. Replace the start index in its mask loop by 1, so only the full bank is installed. Run:
```js
const rows=[];
for(let n=2;n<=8;n++){
 let got=null;
 outer:for(let p of [5,7,11,13,17,19,23,29])for(let C=0;C<p;C++)
  if(find(p,C,n)){got=p;break outer;}
 rows.push(got);
}
if(rows.join()!=="11,13,17,19,23,23,29")throw Error(rows);
const ratios=Array.from({length:13},(_,i)=>i).filter(C=>find(13,C,3));
if(ratios.join()!=="6,8,11")throw Error(ratios);
```
At 2 and 3 every valid full third mask shares an omitted residue with the entire allowed prefix in this model. Indeed at 3 the alternating prefix oscillates between at most two residues, and both subsequent full gaps are 0 mod 3; at 2 all gaps are even. For the height search, the middle full gap F=C+5K must be divisible by all primes through 7 (a nonconstant progression of length nine would fill any such wheel), hence by 210. The mod-2 and mod-5 tests force 10|K: for 2 use even C,K; for 5, F=0 mod 5 implies C=0, and the alternating prefix otherwise visits all five residues via its four marks. At the obstruction prime K is a unit, and the ratios above are exhaustive. Unit filler and the two first-hit rules give C=K nonzero mod 3, full t=2 mod 3 and C+tK>2F. These reduce the sharp search to:
```js
const P=[2,3,5,7,11,13,17,19,23,29,31],I=P.indexOf(13);
function board(C,K,t){
 let X=[0],x=0;
 for(let i=0;i<24;i++){x+=C+(i<8?(i%2===0?K:0):i<16?5*K:t*K);X.push(x);}
 return P.map(p=>((1n<<BigInt(p))-1n)^X.reduce((v,x)=>v|1n<<BigInt(x%p),0n));
}
let best=10080,ties=[];
for(let F=210;2*F<best;F+=210)for(let K=10;5*K<F;K+=10){
 const C=F-5*K;if(C%3===0||C%3!==K%3||K%13===0||!ratios.some(s=>(C-s*K)%13===0))continue;
 let B=[];
 for(let t=8;C+t*K<=best;t+=3){
  const H=C+t*K;if(H<=2*F)continue;
  const m=board(C,K,t);if(!m.every(Boolean))continue;
  for(let i=0;i<B.length;i++){
   if(!m.every((x,j)=>x&B[i][1][j]))continue;
   for(let j=0;j<i;j++){
    if(m[I]&B[i][1][I]&B[j][1][I])continue;
    if(m.every((x,z)=>(x&B[j][1][z])&&(B[i][1][z]&B[j][1][z]))){
     if(H<best){best=H;ties=[];}
     ties.push([H,C,K,F,[B[j][0],B[i][0],t],[B[j][1][I],B[i][1][I],m[I]].map(String)]);
    }
   }
  }
  B.push([t,m]);
 }
}
if(JSON.stringify(ties)!=='[[10080,580,10,630,[635,866,950],["384","260","132"]]]')throw Error(JSON.stringify(ties));
```
Each pair sees at most 33 addresses, so larger primes cannot disqualify a pair. All statements concern synthetic branches, not consecutive primes.
