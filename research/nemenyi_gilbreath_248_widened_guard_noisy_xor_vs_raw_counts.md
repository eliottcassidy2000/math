# Hot-drop guard: fixed XOR and raw-sum fault prices separate

Use the [109-switch minus-four model](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md) on the actual 248-gap patch. The original stepped guard passes on the reference; its minimal failing flip sets are {98} and {16,17}. This prices certification of the **actual** passing guard, not deciding every alternative or the further combined-envelope relaxation. Write D=2e+s+1 for e wrong replies and s known erasures.

| Fixed observer | Clean | One erasure | One lie |
|---|---:|---:|---:|
| Arbitrary XORs of switch bits | 2 | 3 | 5 |
| Ordinary contiguous raw-height sums | 2 | 4 | 6 |

## XORs: exact ceil(3D/2)

Take v to flip +98 alone and w to flip +16 and +17 together. They and their sum all fail the guard. The combined flip is checked separately: minimal failing sets alone do not justify monotonicity. Restrict an XOR bank to this two-dimensional plane through the reference. Any one XOR distinguishes at most two of the three nonzero directions, so at distance D at least ceil(3D/2) reads are needed.

For the upper bound, the exact +16 and +98 bits suffice at their actual values. Encode them using (x,y,x+y), which gives distance two. Concatenate floor(D/2) copies and append (x,y) at odd D. Any wrong guard must differ on at least one of these two bits.

## Raw sums: the spanning interval has nuisance switches

Restrict to offsets +16,+17,+20,+21,+98. Their signed changes divided by four are (−1,−1,+1,+1,−1). The following multiset consists of unsafe reference comparisons:
```
{16,17}, {16,17,20}, {16,17,20,21},
{98}, {98}, {20,98}, {21,98}.
```
Any one raw interval distinguishes at most four of the seven multiset entries. Its restriction to these five ordered addresses is one of fifteen nonempty contiguous bands or is empty; the signed-sum table checks the claim directly, including bands spanning the early and late marks. It follows that at least ceil(7D/4) raw reads are required. Repeating the singleton reads at +16 and +98 D times gives the bound 2D from above. These bounds coincide for D=1,2,3; the general raw-sum price remains open.

The replay rebuilds the shared-input diagram from the locally sieved prime slice and checks the unsafe plane and all entries of the raw-count dual. It does not establish the supplied envelope by prime arithmetic.

```js
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const cells=[];let row=raw.map((x,i)=>([0,4].includes(x)?mk(lo+i,x,4-x):x>4?mk(lo+i,x,x-4):x)), F=0,trace=[];
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let d=0;d<=63;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}


const sites=[16,17,20,21,98],ww=[3,7,15,16,16,20,24],signs=[-1,-1,1,1,-1];
const toV=I=>I.reduce((s,i)=>V.includes(i)?s|(1n<<BigInt(V.indexOf(i))):s,0n);
for(const v of [[98],[16,17],[16,17,98]])if(!assignment(toV(v)))throw Error("XOR witness");
if(sites.some((x,i)=>(raw[x-lo]===0?1:-1)!==signs[i]))throw Error("wrong signs");
for(const w of ww)if(!assignment(toV(sites.filter((_,i)=>w>>i&1))))throw Error("raw witness "+w);
let top=0;
for(let i=0;i<5;i++)for(let j=i;j<5;j++)
 top=Math.max(top,ww.filter(w=>signs.slice(i,j+1).reduce((a,v,k)=>a+((w>>(k+i)&1)?v:0),0)!==0).length);
if(top!==4)throw Error("raw dual");
console.log({maxWitnessIncidences:top,multiplicity:ww.length});

```
