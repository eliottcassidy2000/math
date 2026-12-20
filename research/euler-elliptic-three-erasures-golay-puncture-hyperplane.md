# Puncturing the Golay 20-bank leaves a named rank-eight obstruction

The [19–20 bracket](https://github.com/eliottcassidy2000/math/blob/08466a9782c504cd090484ca8f5175e06179e9f0/research/gauss-elliptic-three-erasures-nineteen-twenty-bracket.md) cannot be closed by deleting any coordinate of its specific 20-lane witness, even allowing an arbitrary change of the nine basis rows afterward.

For a deleted lane mask l, index the 512 codewords by their original coefficient vectors u. Call u eligible if every other nonzero codeword has at least four ones off its support, in the punctured code. For every deletion the eligible codewords are exactly the **28 words of weight six**. Their coefficient vectors span the hyperplane u dot (l XOR 511)=0. In particular, there are plenty of eligible rows but they cannot form a basis. The annihilator changes with the deleted lane; keeping only the eligible count would hide it.

```js
const L=[117,14,140,280,463,21,305,134,99,178,11,98,84,168,336,160,320,128,256,265];
function pc(n){let s=0;for(;n;n&=n-1)s++;return s;}
for(let j=0;j<L.length;j++){
 const X=L.filter((_,i)=>i!==j);
 const W=Array.from({length:512},(_,u)=>X.reduce((m,v,i)=>m|((pc(u&v)%2)<<i),0));
 if(new Set(W).size!==512||Math.min(...W.slice(1).map(pc))!==6)throw Error("full code");
 const A=[];
 for(let u=1;u<512;u++){
  const ok=W.every((v,h)=>h===0||h===u||pc(v&~W[u])>=4);
  if(ok!==(pc(W[u])===6))throw Error("eligible set");
  if(ok)A.push(u);
 }
 const ann=Array.from({length:511},(_,i)=>i+1).filter(x=>A.every(u=>pc(u&x)%2===0));
 if(A.length!==28||ann.length!==1||ann[0]!==(L[j]^511))throw Error("named hyperplane");
}
console.log("all 20 deletions: 28 eligible rows of rank eight");
```

This excludes all rebases of each single-coordinate puncture of this witness, not arbitrary 19-lane codes.
