# Half-gap cap five: row nine is exactly 72, with three maximal words

The [unrestricted cap-five admissibility ceiling](https://github.com/eliottcassidy2000/math/blob/1bbc01e5132cd8d5247e8ce21442dadee3a0a945/research/euler-gilbreath-cap-five-wheel-saturation-74.md) is 74 half-gaps. Requiring the ninth difference row to be binary lowers it to **exactly 72**. There are exactly **three** all-wheel-admissible 74-gap words up to reversal: two first cool at row 10, one only at row 15. Thus demanding more length can force later entry into the binary regime, even when the cap is unchanged. This is a wheel-admissibility census, not an observation about consecutive primes.

| Half-gaps | Counts by first binary row, up to reversal |
|--:|:--|
|73|10: 38; 11: 5; 12: 2; 13: 2; 14: 5; 15: 24; 18: 1|
|74|10: 2; 15: 1|

To exclude 73 or more at depth nine, any candidate has at least 74 endpoints and therefore must stay in one of the four surviving 23-wheel stretches that have at least 74 vertices. Enumerate all bounded-step subsequences in those stretches; retain omitted-residue masks through 73. Larger primes cannot exhaust a residue system with at most 75 endpoints. Quotient by reversing the gap word and test the first binary row. A literal 72-gap witness is checked independently below. The third maximal word is recorded by the replay in `late[0]`.

This uses the short right edge for cooling and the actual omitted residues for admissibility. A start-phase wheel or a total length alone does not distinguish the 10- and 15-row extremizers.

```js
let Q=1,V=[0];
for(const p of [3,5,7,11,13,17,19]){
 let U=[];
 for(let k=0;k<p;k++)for(const r of V){let x=r+k*Q;if((2*x+1)%p)U.push(x);}
 V=U;Q*=p;
}
let R=[],run=[],last=-Infinity;
// Scan one full wheel and enough of the next copy to flush the wrap run.
for(let q=0;q<=23;q++)for(const r of V){
 if(q===23&&r>1000)break;
 const x=q*Q+r;if((2*x+1)%23===0)continue;
 if(x-last>5){
  if(run.length>=74)R.push(run.map(x=>x-run[0]));
  run=[];
 }
 run.push(x);last=x;
}

if(R.map(a=>a.length).join()!=="79,74,74,79"||run[0]<23*Q)throw Error("stretches");
const P=[29,31,37,41,43,47,53,59,61,67,71,73],full=P.map(p=>(1n<<BigInt(p))-1n);
const seen=new Set(),counts={73:{},74:{}};const late=[];
function cool(g){let d=0;while(g.some(v=>v>1)){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));d++;}return d;}
for(const a of R){
 const B=a.map(x=>P.map(p=>1n<<BigInt(x%p)));
 function go(i,S,U){
  if(S.length+a.length-1-i<74)return;
  if(S.length>=74){
   const g=S.slice(1).map((x,i)=>x-S[i]), f=g.join(), r=g.slice().reverse().join(),key=f<r?f:r;
   if(!seen.has(key)){seen.add(key);
    if(g.length>74)throw Error("ceiling");
    const d=cool(g);counts[g.length][d]=(counts[g.length][d]??0)+1;
    if(g.length===74&&d===15)late.push(g);
   }
  }
  for(let j=i+1;j<a.length&&(i<0||a[j]-a[i]<=5);j++){
   const W=U.map((v,k)=>v|B[j][k]);if(W.some((m,k)=>m===full[k]))continue;
   S.push(a[j]);go(j,S,W);S.pop();
  }
 }
 go(-1,[],P.map(()=>0n));
}
if(JSON.stringify(counts)!=='{"73":{"10":38,"11":5,"12":2,"13":2,"14":5,"15":24,"18":1},"74":{"10":2,"15":1}}')throw Error("census");
const g=[1,2,3,1,3,2,4,5,1,5,4,5,4,3,5,3,4,3,3,5,4,2,1,2,3,4,5,4,2,4,3,3,2,1,2,4,5,3,1,5,1,5,1,2,1,2,4,3,3,5,3,4,3,5,3,4,2,1,5,4,3,2,4,5,4,3,2,1,5,4,2,3],A=[0];for(const x of g)A.push(A.at(-1)+x);
if(g.length!==72||g.some(x=>x<1||x>5)||cool(g)!==9)throw Error("row nine witness");
for(const p of [3,5,7,11,13,17,19,23,...P])
 if(new Set(A.map(x=>x%p)).size===p)throw Error("admissibility");

```
