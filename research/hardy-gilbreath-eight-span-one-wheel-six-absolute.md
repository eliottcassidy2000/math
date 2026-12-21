# Exactly one wheel prime costs six additional absolute guards

For the eight-append startup span model, count a global prime-divisibility predicate D_q separately from an exclusion A_z of one absolute composite. The exact frontier for zero, one, two or three wheel primes is:

| wheel predicates | minimum additional absolute exclusions | number of optimal banks |
|---:|---:|---:|
| 0 | 30 | 1120 |
| 1 | 6 | 3 |
| 2 | 1 | 1 |
| 3 | 0 | 1 |

The zero row is [Cauchy's exact census](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md). The last two rows are the [hybrid three-predicate classification](https://github.com/eliottcassidy2000/math/blob/963c2d0584b57ebcbb456f67106f9514ec81ee1e/research/hardy-gilbreath-eight-span-forced-wheel-primes.md). This note closes the one-wheel row, identically whether the eighth endpoint is capped or pinned. The model tests all eight intermediate bottoms and inherits the verified finite span panel from prefix 45 onward.

## Why the lone prime must be 3

Eleven bad tapes each have a single composite, with the distinct composites 9,15,21,25,27,33,35,39,45,49,51 (their exact-endpoint witnesses are in Cauchy's replay). Among primes other than 3, the largest number of these covered by one divisibility test is four, by prime 5. Thus every other choice requires at least seven absolute exclusions. The test at 3 leaves only 25,35,49 from this singleton list.

After applying D_3, the exact inclusion-minimal family of composite sets of unsafe tapes is:
```
25
35
49
55 65
65 77
55 77
77 85
65 91 95
115 119 121 125
115 119 121 143 145
115 119 121 143 155
115 119 121 145 155
```
Every listed set has an unsafe pinned witness. The singleton sets force 25,35,49. The next five constraints require at least two more values, and the only two-value cover of those five is {65,77}: the first three are the edges of a triangle on {55,65,77}, then {77,85} rules out {55,65}, and {65,91,95} rules out {55,77}. The last four constraints are disjoint from all those values and have intersection {115,119,121}. Thus all three optimal banks use D_3 and exclude 25,35,49,65,77, plus exactly one of 115,119,121.

## Replay

The rows below enumerate both inequalities and exact endpoint equality in one pass. The old tape begins at prime 3, and its driver values are carried into each hypothetical fold.
```js
const P=[];for(let p=2;p<=251;p++)if(P.every(q=>p%q))P.push(p);P.shift();
const ps=new Set(P), bad=new Set,pinned=new Set;
let base=[];
for(let n=0;n<=44;n++){
 const p=P[n],end=P[n+8],a=[];if(n){let x=(p-P[n-1])/2,N=[x];
  for(let y of base){x=Math.abs(x-y);N.push(x);}base=N;}
 for(let x=p+2;x<=end;x+=2)if(x%3)a.push(x);
 const E=Array.from({length:9},(_,i)=>new Int16Array(n+i));E[0].set(base);
 function go(k,i,r,mask,failed){
  if(k===8){if(failed){bad.add(mask);if(r===end)pinned.add(mask);}return;}
  let d=E[k],f=E[k+1];
  for(let j=i;j<=a.length-8+k;j++){
   let z=a[j],x=(z-r)/2;
   if(!failed){f[0]=x;for(let t=0;t<d.length;t++){x=Math.abs(x-d[t]);f[t+1]=x;}}
   go(k+1,j+1,z,ps.has(z)?mask:mask|1n<<BigInt(z),failed||x>1);
  }
 }
 go(0,0,p,0n,false);
}
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
function minimal(B){
 let C=[];for(let x of [...B].sort((a,b)=>pc(a)-pc(b)))if(!C.some(y=>(x&y)===y))C.push(x);
 return C.map(x=>Array.from({length:252},(_,i)=>i).filter(i=>x>>BigInt(i)&1n).join(",")).sort();
}
const expected=["115,119,121,125","115,119,121,143,145","115,119,121,143,155","115,119,121,145,155","25","35","49","55,65","55,77","65,77","65,91,95","77,85"];
if(String(minimal(bad))!==String(expected)||String(minimal(pinned))!==String(expected))throw Error("census");
```

No interpretation as actual consecutive-prime tapes or infinite recharge is asserted.
