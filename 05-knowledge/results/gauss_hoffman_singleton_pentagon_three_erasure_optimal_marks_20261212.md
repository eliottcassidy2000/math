# Five reliable marks or six erasable marks: exact three-erasure protection for the Hoffman–Singleton pentagon pin

December 12, 2026. This is about the saturated rank-21 integral eigenspace (L=\ker_\mathbb Z(A+3I)), not the full rational spectrum and not a Moore-57 existence claim.

Keep the 25 original edge-sum readings at the four consecutive pentagon centers 0,1,2,3. A supplemental mark reads the value at a single physical vertex. The question is how many fixed marks make **every allowed three-erasure survivor an integral primitive read** on L. A survivor is integral primitive if its rows span the integer dual of L; equivalently its matrix in a saturated basis has all 21 nonzero Smith factors equal to one. Unlike rational recovery, this recovers buffers reduced modulo *any* modulus with no extra digit.

| Where the three erasures may occur | Minimum extra marks | One optimal set |
|---|---:|---|
| The 25 old edge sums only; the extra marks are reliable | **5** | 5,6,7,44,49 |
| Anywhere, including the extra marks | **6** | 5,6,22,23,44,49 |

The second row also supplies one-error-plus-one-erasure correction at every modulus, since two competing messages would disagree on at most three positions of the intact bank. This extends Euler's four extra marks for two erasures and [Fermat's exact integral survivor census](https://github.com/eliottcassidy2000/math/commit/2289198ed4716d9a0e230cb762bbd4b4201b2893) for the 26-read bank.

## Lower bounds: two binary filters and a quinary survivor

For an erased set of old reads, compute the kernel of the surviving read modulo two **in a saturated basis of L**, then record the supports of all its nonzero vectors on the 50 direct vertex marks. A mark set succeeds exactly when it hits each of those supports. There are 81 different nonzero masks for old two-erasure patterns and 101 for old three-erasure patterns. Checking the 230,300 four-sets against the first bank leaves 65; **none** hits every member of the second bank. Any smaller set could be padded to four, so this proves the reliable-mark lower bound using only characteristic two.

Now suppose there are five marks and three erasures can occur anywhere. Erase any two old edge reads and any one mark. Each of the five four-subsets of marks must belong to the family of 65 binary two-erasure repairs. The census has exactly one five-set with this property, (29,34,39,44,49), i.e. the five Y(k,4) positions in the omitted column. But it fails already with no erasures modulo five: Euler's row ramp X(i,j)=i, Y(k,l)=0 remains invisible. The replay checks this on the saturated lattice, so it does not use an extra mod-five vector from the unsaturated kernel equation. This excludes every five-set and hence all smaller sets. The binary lower bound alone does not distinguish the two budgets.

## Upper bounds: full Smith, not small-prime sampling

Compute a saturated basis by carrying the unimodular column operations reducing A+3I into the matrix of all 175 edge and 50 vertex reads, then retain the 21 zero columns. This is the saturated-lattice replay method of [Kaczynski's four-star census](https://github.com/eliottcassidy2000/math/commit/5cf8e429bb556390da128f1b2dd6f8a2faedeb02). For the five marked set verify all 2,300 triples of old reads, and for the six marked set verify all 4,495 triples among the 31 reads. The exact Smith factors of every survivor are 21 ones. In particular this rules out arbitrary unanticipated primes, not just the 2,3,5 already seen in nearby banks.

This is a deletion-stable lattice certificate for a fixed physical chart. Losing access to three marks and retaining the old lattice are different from working only over the reals or compensating by extra binary precision.

## Exact replay

The generator and Smith elimination follow the public four-star notes. BigInt is used for Smith computations; modulo-two masks and the four-set hitting census are exact.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);

function smith(M,F=[]){
 let k=0;
 const m=M.length,n=M[0].length;M=M.map(r=>r.map(BigInt));F=F.map(r=>r.map(BigInt));
 function cs(a,b){for(const R of [M,F])for(const r of R)[r[a],r[b]]=[r[b],r[a]]}
 function rs(a,b){[M[a],M[b]]=[M[b],M[a]]}
 function row(a,b,q){for(let j=0;j<n;j++)M[a][j]-=q*M[b][j]}
 function col(a,b,q){for(const R of [M,F])for(const r of R)r[a]-=q*r[b]}
 for(;k<Math.min(m,n);k++){
 let x=-1,y=-1;
 for(let i=k;i<m&&x<0;i++)for(let j=k;j<n;j++)if(M[i][j]){x=i;y=j;break}
 if(x<0)break;
 rs(k,x);cs(k,y);
 while(true){
  for(let i=k+1;i<m;i++)while(M[i][k]){
   row(i,k,M[i][k]/M[k][k]);if(M[i][k])rs(i,k)
  }
  for(let j=k+1;j<n;j++)while(M[k][j]){
   col(j,k,M[k][j]/M[k][k]);if(M[k][j])cs(j,k)
  }
  if(M.slice(k+1).some(r=>r[k]))continue;
  let h=-1;for(let i=k+1;i<m&&h<0;i++)for(let j=k+1;j<n;j++)if(M[i][j]%M[k][k]){h=i;break}
  if(h<0)break;row(k,h,-1n);
 }
 }
 return {k,diag:Array.from({length:k},(_,i)=>String(M[i][i]<0?-M[i][i]:M[i][i])),F};
}
function nullsp(A,p,n){
 let a=A.map(r=>r.map(x=>(x%p+p)%p)),k=0,piv=[];
 const inv=Array.from({length:p},(_,x)=>{if(!x)return 0;for(let i=1;i<p;i++)if(i*x%p===1)return i;});
 for(let j=0;j<n&&k<a.length;j++){
  let i=k;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;
  [a[i],a[k]]=[a[k],a[i]];const v=inv[a[k][j]];for(let l=j;l<n;l++)a[k][l]=v*a[k][l]%p;
  for(let i=0;i<a.length;i++)if(i!==k&&a[i][j]){let u=a[i][j];for(let l=j;l<n;l++)a[i][l]=(a[i][l]-u*a[k][l]%p+p)%p;}
  piv.push(j);k++;
 }
 let out=[];
 for(let j=0;j<n;j++)if(!piv.includes(j)){let x=Array(n).fill(0);x[j]=1;for(let i=0;i<piv.length;i++)x[piv[i]]=(p-a[i][j])%p;out.push(x);}
 return out;
}
const encodeObs=E.map(([a,b])=>H.map((_,j)=>Number(j===a||j===b)));
const physical=H.map((_,i)=>H.map((_,j)=>Number(i===j)));
const s0=smith(H.map((r,i)=>H.map((_,j)=>3*Number(i===j)+Number(r.includes(j)))),encodeObs.concat(physical));
if(s0.k!==29||s0.diag.filter(x=>x==="5").length!==8)throw Error("kernel basis");
const K=s0.F.map(r=>r.slice(s0.k).map(Number));
const B=E.flatMap(([a,b],i)=>Math.min(a,b)<4?[i]:[]);
const allV=Array.from({length:50},(_,i)=>1n<<BigInt(i));
function choose(n,k,run,start=0,W=[]){if(!k){run(W);return;}for(let i=start;i<=n-k;i++)choose(n,k-1,run,i+1,[...W,i]);}
function masks(k){
 const out=new Set();
 choose(25,k,erased=>{
  const z=nullsp(B.filter((_,i)=>!erased.includes(i)).map(j=>K[j]),2,21);
  const b=z.map(y=>K.slice(175).reduce((x,r,i)=>Number(y.reduce((s,a,j)=>s+a*r[j],0)%2!==0)?x|allV[i]:x,0n));
  for(let i=1;i<1<<b.length;i++){let v=0n;for(let j=0;j<b.length;j++)if(i>>j&1)v^=b[j];if(v)out.add(v);}
 });return [...out].sort((a,b)=>Number(a-b));
}
const two=masks(2),three=masks(3),S=new Set();
const bits=A=>A.reduce((b,i)=>b|allV[i],0n);
choose(50,4,A=>{const z=bits(A);if(two.every(x=>x&z))S.add(z);});
if(S.size!==65||[...S].some(z=>three.every(x=>x&z)))throw Error("reliable lower bound");
const S5=[];
for(let z of S)for(let v of allV)if(!(v&z)){
 const m=z|v;if(S5.includes(m))continue;
 if(allV.every(u=>!(u&m)||S.has(m^u)))S5.push(m);
}
if(S5.length!==1||S5[0]!==bits([29,34,39,44,49]))throw Error("full lower bound");
const fullY=B.concat([29,34,39,44,49].map(x=>175+x));
if(!nullsp(fullY.map(x=>K[x]),5,21).length)throw Error("surviving quinary check");
let n5=0,n6=0;
const v5=[5,6,7,44,49].map(x=>175+x),v6=[5,6,22,23,44,49].map(x=>175+x);
function unit(A){const z=smith(A.map(j=>K[j]));if(z.k!==21||z.diag.at(-1)!=="1")throw Error("nonprimitive survivor");}
choose(25,3,e=>{unit(B.filter((_,i)=>!e.includes(i)).concat(v5));n5++;});
choose(31,3,e=>{unit(B.concat(v6).filter((_,i)=>!e.includes(i)));n6++;});
console.log({binaryTwo:two.length,binaryThree:three.length,fourSets:S.size,fiveCandidate:S5.map(String),n5,n6});
```
