# The five perfect-mark classes differ in access to the next eight-cube frontiers

The [closed eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) gives points (20 centers,20 marks), (21,19), and (22,16). How many centers must be removed from a fixed 20-mark optimum to reach either of the latter two? The answer depends on the projective-free cube isometry class. Use the five (8,20,3) classes in the order of the [Östergård–Baicheva–Kolev electronic supplement](https://users.aalto.fi/~pat/opt/20.txt).

| Class | Removed for (21,19) | Targets at minimum | Removed for (22,16) | Targets at minimum |
|---|---:|---:|---:|---:|
| 1 | 4 | 4 | 1 | 4 |
| 2 | 4 | 4 | 2 | 4 |
| 3 | 4 | 32 | 3 | 16 |
| 4 | 0 | 1 | 1 | 9 |
| 5 | 0 | 8 | 1 | 72 |

Targets are labelled subsets of the fixed cube, not counted modulo stabilizers. In particular, the first class is just one deletion away from the 22-center frontier but four deletions from the 21-center frontier. They are not nested edit neighborhoods. Class 1 witnesses: remove 7 and add 4,87,143 for the larger target; remove 7,85,142,228 and add 4,87,143,238,245 for the smaller target. Class 5 can reach (21,19) by adding 52 without dropping any center.

## Proof and replay

A feasible set has no distance-two pair, and its distance-one edges form a matching. Its marks are the centers not incident to that matching. These conditions are equivalent to the distance-four rule within a parity shore and the marked open/closed-center rule across shores.

For k deletions, choose their subset Z in the source A of size 20, freeze B=A\\Z, and add exactly size−20+k new centers, drawn outside A (so the number of deletions is exact). Reject any new word at distance two from B and enforce the same for pairs of appended words. A candidate can touch at most one point of B at distance one since B is distance-three. During extension store each active contact's endpoints, rejecting a second contact at the same center or a budget overflow. These rejections are monotone under adding words. Every surviving target occurs once since its removed and added subsets are unique. This certificate uses the supplement to exhaust all five starting classes, and the following code to exhaust target neighborhoods. No claim about global shtuka gluing follows.

Download the supplement as plain text and pass that string to `check` after this code.

```js
function census(A,size,k,minMarks){
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 const all=Array.from({length:256},(_,x)=>x),d=all.map(x=>all.map(y=>pop(x^y)));const add=all.filter(x=>!A.includes(x));
 let N=0,w=null,work=0;
 function filter(B,Z,i,left){
   if(left){for(let j=i;j+left<=A.length;j++)filter(B,Z.concat(A[j]),j+1,left-1);return;}
   B=A.filter(x=>!Z.includes(x));
   let L=add.filter(x=>B.every(y=>d[x][y]!==2));
   const touch=new Uint8Array(256),nei=L.map(x=>B.find(y=>d[x][y]===1)??-1);
   function grow(S,X,l,ct){
    work++;if(!l){N++;w??=[Z,S];return;}
    for(let j=0;j+l<=X.length;j++){
      const i=X[j],x=L[i];let y=nei[i];
      for(let z of S)if(d[x][z]===1){if(y>=0){y=-2;break;}y=z;}
      if(y===-2||y>=0&&(touch[y]||2*(ct+1)>size-minMarks))continue;
      if(y>=0){touch[x]++;touch[y]++;}
      grow(S.concat(x),X.slice(j+1).filter(a=>d[L[a]][x]!==2),l-1,ct+(y>=0));
      if(y>=0){touch[x]--;touch[y]--;}
    }
   }
   grow([],L.map((_,i)=>i),size-B.length,0);
 }
 filter(A,[],0,k);
 return {N,w,work};
}
function check(supplement) {
  const a=supplement.trim().split(/\s+/).map(Number), C=[];
  if(a.length!==107 || a[0]!==5 || a[1]!==8)throw Error('input');
  for(let i=0;i<5;i++)C.push(a.slice(3+21*i,23+21*i));
  const table=C.map(A=>[[21,19],[22,16]].map(([size,m])=>{
    for(let k=0;k<=4;k++){const r=census(A,size,k,m);if(r.N)return [k,r.N];}
    throw Error('no witness');
  }));
  if(JSON.stringify(table)!=='[[[4,4],[1,4]],[[4,4],[2,4]],[[4,32],[3,16]],[[0,1],[1,9]],[[0,8],[1,72]]]')throw Error(table);
  return table;
}
```
