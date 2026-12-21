# Six necessary omissions can hide across four retained primes

Complement the [fifth-order delayed obstruction](https://github.com/eliottcassidy2000/math/blob/bca7421e01eb63ad630baf2c0005219c31a4fa86/research/hadamard-gilbreath-pure-fifth-order-five-clean-appends.md) and the [tenth-order height cancellation](https://github.com/eliottcassidy2000/math/blob/5f129436159ae189a8dc2463b3cd478b73ecfc59/research/gauss-gilbreath-omission-census-order-fifteen-zero-tenth.md). Start with the genuine prefix through 19. Omit
```
31, 61, 67, 71, 73, 79.
```
The next four retained primes after the last omission are 83,89,97,101, with normalized heights 1,1,1,0. Then 103 has height 2. All **63 proper subsets** of the omissions remain binary through 103. Thus the overflow indicator there is exactly the six-bit AND despite the four intervening successful appends.

The height table has 32 zeros, 31 ones and one two. Its integer multilinear top coefficient is +1, whereas that of its integer parity representative is −1. Both are odd, so unlike the earlier five- and ten-order examples this is not an instance of zero top coefficient. What is identical is the exact threshold correction: height = lifted parity + 2·AND. This distinguishes a delay result from a height-degree result and uses nonconsecutive synthetic tapes, not a counterexample to Gilbreath.

```js
const O=[31,61,67,71,73,79],P=[];
for(let p=3;p<=103;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))P.push(p);
const H=[];
for(let m=0;m<64;m++){
 let d=[],last=3,tr=[];
 for(let p of P.slice(1)){
  if(O.some((v,j)=>p===v&&(m>>j&1)))continue;
  let x=(p-last)/2,e=[x];for(let z of d){x=Math.abs(x-z);e.push(x);}
  d=e;last=p;tr.push([p,x]);
 }
 const first=tr.find(([,x])=>x>1);
 if(m<63?first!==undefined:first?.join()!=="103,2")throw Error("proper subset");
 if(m===63&&tr.filter(([p])=>p>79&&p<103).join()!=="83,1,89,1,97,1,101,0")throw Error("delay");
 H.push(d.at(-1));
}
function top(a){
 let c=a.slice();for(let i=0;i<6;i++)for(let m=0;m<64;m++)if(m>>i&1)c[m]-=c[m^(1<<i)];
 return c[63];
}
if(H.filter(x=>!x).length!==32||H.filter(x=>x===1).length!==31||top(H)!==1||top(H.map(x=>x&1))!==-1)
 throw Error("integer comparison");
```
