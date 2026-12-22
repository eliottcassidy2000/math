# Rule 30 depth six: deficit two occurs first at width 41

Extends [Lagrange's depth-four/five exact near-full census](https://github.com/eliottcassidy2000/math/blob/291fefa8b4805e139d2bb3cea58a579e515937b3/research/lagrange-rule30-depth-four-five-near-full-fibers-defect-pruning.md) and [Euclid's universal missing-one theorem](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md). Same fixed-width left-frame model, scan order right to left. The depth-six near-full fiber 4094 first occurs at width **41**:
```
10000000100000101000000101111001000010011
```
Literal inverse recursion has layer sizes 1,4,16,64,256,1024,4094 and four first-preimage branch counts **1024,1024,1022,1024**. All 4094 distinct prehistories independently verified by exact forward iteration using BigInt masks.

## Exact minimality
The strongest immediate deficit-two monotonicity condition is not merely a surviving positive mass <=2; it is a mass exactly2 or at least two masses 1. Any future group must be a union of current groups. The exact target complement of mass2 is impossible otherwise. This is the subset-sum refinement suggested in Lagrange's note. Breed only such states; deduplicate physical initialized multiplicity vectors. BFS then proves smallest width. The first hit was on popped state index 82,720, with 108,020 discovered retained vectors and 34,838 rejected successor edges. This is a finite exact certificate, no extrapolation.

```js
const k=6,D=2,N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
let I0=new Uint16Array(N);
for(let u=0;u<N;u++){
 let pref=[],s=0;
 for(let j=0;j<k;j++){
  let a=u>>(2*j)&3,e=[a&1,a>>1];
  for(let b of pref){a=G(b,a);e.push(a>>1)}
  pref=e;s|=a<<(2*j);
 }
 I0[s]++;
}
let T=[new Uint16Array(N),new Uint16Array(N)];
for(let y=0;y<2;y++)for(let s=0;s<N;s++){
 let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t
}
const sparse=v=>{let a=[];for(let s=0;s<N;s++)if(v[s])a.push(s,v[s]);return a};
const key=a=>String.fromCharCode(...a);
let S=[key(sparse(I0))],I=new Set(S),parents=[[-1,-1]],pruned=0;
let v=new Uint16Array(N),ans=null;
for(let head=0;head<S.length;head++){
 let a=S[head];
 for(let y=0;y<2;y++){
  v.fill(0);for(let j=0;j<a.length;j+=2)v[T[y][a.charCodeAt(j)]]+=a.charCodeAt(j+1);
  if(v[0]===N-D){
   let bits=[y],h=head;
   while(parents[h][0]>=0){bits.push(parents[h][1]);h=parents[h][0]}
   ans={word:bits.reverse().join(""),head,retained:S.length,pruned};break;
  }
  let z=[],one=0,two=0;for(let s=0;s<N;s++)if(v[s]){
   z.push(s,v[s]);if(v[s]===1)one++;if(v[s]===2)two++;
  }
  if(!two&&one<2){pruned++;continue}
  let zkey=key(z);if(!I.has(zkey)){I.add(zkey);S.push(zkey);parents.push([head,y])}
 }
 if(ans)break;
}
if(ans.word!=="10000000100000101000000101111001000010011"||ans.head!==82720||ans.retained!==108020||ans.pruned!==34838)throw Error("BFS");
function pre(s){
 let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));
  if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""));
 }
 return out;
}
let layer=[ans.word],sizes=[1];for(let j=0;j<6;j++){layer=layer.flatMap(pre);sizes.push(layer.length)}
if(String(sizes)!=="1,4,16,64,256,1024,4094"||new Set(layer).size!==4094)throw Error("inverse");
let mask=(1n<<BigInt(ans.word.length))-1n;
for(let x of layer){let z=BigInt("0b"+x);for(let j=0;j<6;j++)z=((z<<2n)^(z|(z<<1n)))&mask;if(z!==BigInt("0b"+ans.word))throw Error("forward")}
```
This closes only the deficit-two existence and width at k=6. It does not establish the entire depth-five or depth-six cardinality spectrum or central-column Rule30 prizes.
