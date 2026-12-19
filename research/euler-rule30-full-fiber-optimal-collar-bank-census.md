# How many optimal Rule 30 collar banks are there?

Use the full time-64 inherited fiber and compact-support ancestry of [Hadamard's exact audit](https://github.com/eliottcassidy2000/math/blob/f00985eb71309418f4b0d46b0d0517e063936235/research/hadamard-rule30-full-fiber-ancestor-depth-and-rim-budget.md). Each candidate read is a named cell in a prior left collar. Its signature is the subset of the remaining non-genuine rows it rejects.

| Ancestry depth | Minimum reads | Different optimal sets of signatures | Different optimal sets of named reads |
|---:|---:|---:|---:|
| 9 | 5 | 61 | 594 |
| 10 | 4 | 246 | 398 |
| 11 | 3 | 65 | 104 |
| 12 | 2 | 9 | 12 |
| 13 | 1 | 1 | 11 |
| 14 | 1 | 1 | 68 |

Thus 594 five-read physical banks at depth 9 represent only 61 ways of excluding alternatives. Conversely increasing depth 13→14 keeps the optimal logical bank unique while greatly increasing the usable read locations. The census is for exact noiseless reads; distinct banks do not by themselves establish fault tolerance, and nothing here extends to the stationary center.

To replay, take the first code block at the linked commit up to (but excluding) `const expected=`; it produces `witnesses`. Append:
```js
const out=[];
for(let k=9;k<15;k++){
  const w=witnesses[k].map(x=>x.marks), F=(1n<<BigInt(w.length))-1n;
  const bags=new Map();
  for(let i=0;i<16*k;i++){
    const sig=w.reduce((m,x,j)=>m|((x>>BigInt(i)&1n)<<BigInt(j)),0n);
    if(sig)bags.set(sig,(bags.get(sig)??0)+1);
  }
  const C=[...bags], min=[5,4,3,2,1,1][k-9];
  let types=0,physical=0;
  function count(at,left,m,weight){
    if(!left){if(m===F){types++;physical+=weight}return;}
    if(C.length-at<left)return;
    for(let j=at;j<C.length;j++){
      const [v,q]=C[j];if((m|v)!==m)count(j+1,left-1,m|v,weight*q);
    }
  }
  count(0,min,0n,1);out.push([types,physical]);
}
if(JSON.stringify(out)!=="[[61,594],[246,398],[65,104],[9,12],[1,11],[1,68]]")throw Error("bank census");
```
Every optimal bank uses each signature at most once; duplicate signatures would make a read removable. At a leaf of the subset enumeration the product of bag sizes is exactly the number of corresponding named banks. The bare count of banks is therefore a quotient-plus-fiber count, comparable to named versus isomorphic tournament tilings.
