# Two wrong reports on the five-bit Petersen register

Keep the five original bits of the projective-plane bank, with the balance bit deleted. To correct two arbitrary wrong bits anywhere in old and new reports, the additional budgets are:

| New reports | Unrestricted | Individually fair across the ten states |
|---|---:|---:|
| Boolean | 5 | 6 |
| XOR | 8 | 12 |

These are systematic extensions, with fresh evaluations on the underlying state. For the fair-XOR optimum repetitions of a function are independent physical reports and are allowed. Without repetitions even up to complement, fair XOR cannot achieve the target distance. The earlier [one-error bounds](https://github.com/eliottcassidy2000/math/blob/f16f6f9a11b53d33966d06867923911d32c531fb/research/project-zeros-petersen-physical-and-xor-fault-checks.md), [six-bit fair Boolean bounds](https://github.com/eliottcassidy2000/math/blob/e5caf92dc81232952e2eb9332e077bd499da4d3b/research/cauchy-project-zeros-petersen-balanced-fault-columns.md) and [six-bit fair XOR bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/fae8d774d47711fc624bba3d99105e9ea89f3910/concepts/exact-vs-noisy-traces/petersen-fair-xor-checks-repeat-singletons.md) do not give these punctured budgets.

## Boolean checks

Use V_i={i,i+1} and W_i={i,i+1,i+3}, subscripts mod 5. A spoke V_i,W_i is at physical distance one, and rim and star edges have distance two. Two wrong reports require total distance at least five. With four Boolean checks, spoke labels must thus be bitwise complements. The rim and star then force the five V labels to have pairwise distance at least three: every two indices are adjacent on the rim or star. Length four cannot hold five such words: after translating one to zero, the others must weigh at least three, and any two distinct length-four words of weight at least three are within distance two. The five-check witness in row order V_0,…,V_4,W_0,…,W_4 is (0,19,9,2,25,15,12,20,21,7), using the binary expansions as labels.

For fairness, the five-check search below is exhaustive and visits 3,128 accepted partial assignments. It fixes the first label to zero by complementing output bits, prunes by all physical distances, and only discards an incomplete column if its number of ones can no longer be five. A six-check fair witness is (0,19,56,34,62,15,12,55,21,41).

## XOR checks

The physical difference supports consist of five singletons, ten pairs, ten triples, and five quadruples. For any such support M the sum of its selected check columns must weigh at least 5−|M|. Check-output coordinate permutations do not affect the constraints. In order of input sites, sort the check rows by their successive column bits: within a group where all earlier bits agree, the next bit may be taken as a block of zeros followed by ones. Branch on the number of ones in each group. Pruning only by support constraints whose columns are all assigned gives no length-seven solution (162 visited partial states); padding would extend any shorter solution to seven. The length-eight witness is given by column masks (240,204,170,86,105).

Fair XOR functions on the six-bit bank, up to complement, are only its coordinate bits: choose the representative mask of size at most three, using the odd total parity to pass to its complement. Size two has six positive states. Size three has 3+4t positives, where t is 0 or 1 according as that triple is a nonface or face, by inclusion–exclusion and the 2-(6,3,2) design. Thus after puncturing the fair functions are just the original five and the all-five parity, which is the complement of the hidden balance coordinate. Every original six-coordinate pair occurs as a distance-two difference. Effective total multiplicities n_i must satisfy n_i+n_j≥5 for every pair, and this also protects every distance-four pair. Their sum is at least 17: if the least is at most two, the others are at least five minus that least; otherwise the sum is at least 18. Multiplicities (2,3,3,3,3,3) attain the bound, including when the balance bit is missing and all its reports must be newly bought. Subtract the five kept reports to obtain 12. More generally, to correct t≥1 wrong reports the sharp fair-XOR additional cost after puncture is 6t, from pair sum ≥2t+1 and multiplicities (t,t+1,t+1,t+1,t+1,t+1).

This is a finite fault budget for the specified ten-row observer. It does not construct these checks in prime arrays or guarantee mixed-characteristic descent.

## Exact replay

```js
const pc=Array.from({length:512},(_,x)=>x.toString(2).replace(/0/g,"").length);
const f=[...Array.from({length:5},(_,i)=> (1<<i)|(1<<((i+1)%5))),...Array.from({length:5},(_,i)=>(1<<i)|(1<<((i+1)%5))|(1<<((i+3)%5)))];
const w=new Map();for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)w.set(f[i]^f[j],5-pc[f[i]^f[j]]);
const Q=Array.from({length:5},()=>[]);for(const [q,d] of w)Q[31-Math.clz32(q)].push([q,d]);
function X(r){let nodes=0;const t=[0],c=[];
 function run(i,groups){
  nodes++;if(i===5)return c.slice();
  function fill(j,x,next){
   if(j<groups.length){const [l,n]=groups[j];for(let a=0;a<=n;a++){let tail=next.slice();if(n>a)tail.push([l,n-a]);if(a>0)tail.push([l+n-a,a]);const y=fill(j+1,x+(((1<<a)-1)<<(l+n-a)),tail);if(y)return y;}return null;}
   if(Q[i].some(([q,d])=>pc[x^t[q^(1<<i)]]<d))return null;
   c[i]=x;for(let k=0;k<1<<i;k++)t[(1<<i)+k]=t[k]^x;
   return run(i+1,next);
  }return fill(0,0,[]);
 }return [run(0,[[0,r]]),nodes];
}
function B(r){let nodes=0,req=f.map(a=>f.map(b=>5-pc[a^b]));const d=f.map(()=>Array.from({length:1<<r},(_,i)=>i)),c=Array(10).fill(-1);d[0]=[0];
 function run(D,k){nodes++;if(!k)return c.slice();let i=-1;
 for(let a=0;a<10;a++)if(c[a]<0&&(i<0||D[a].length<D[i].length))i=a;
 for(const x of D[i]){const E=D.map((L,j)=>(i===j||c[j]>=0)?L:L.filter(y=>pc[x^y]>=req[i][j]));if(E.some(L=>!L.length))continue;c[i]=x;let z=run(E,k-1);if(z)return z;c[i]=-1;}return null;
 }return [run(d,10),nodes];
}
function BF(r){let nodes=0,req=f.map(a=>f.map(b=>5-pc[a^b]));const d=f.map(()=>Array.from({length:1<<r},(_,i)=>i)),c=Array(10).fill(-1);d[0]=[0];
 function run(D,k){nodes++;if(!k)return c.slice();let i=-1;
 for(let a=0;a<10;a++)if(c[a]<0&&(i<0||D[a].length<D[i].length))i=a;
 for(const x of D[i]){const E=D.map((L,j)=>(i===j||c[j]>=0)?L:L.filter(y=>pc[x^y]>=req[i][j]));if(E.some(L=>!L.length))continue;c[i]=x;let ok=true;for(let bit=0;bit<r;bit++){let a=c.filter(v=>v>=0&&((v>>bit)&1)).length;if(a>5||a+k-1<5){ok=false;break;}}if(ok){let z=run(E,k-1);if(z)return z;}c[i]=-1;}return null;
 }return [run(d,10),nodes];
}

const bx=[0,19,9,2,25,15,12,20,21,7],bf=[0,19,56,34,62,15,12,55,21,41];
const xa=[240,204,170,86,105], xlab=f.map(m=>xa.reduce((a,b,i)=>m>>i&1?a^b:a,0));
for(const labels of [bx,bf,xlab]) for(let i=0;i<10;i++)for(let j=0;j<i;j++){
 if(pc[f[i]^f[j]]+pc[labels[i]^labels[j]]<5)throw Error("distance");
}
for(let i=0;i<6;i++)if(bf.filter(x=>x>>i&1).length!==5)throw Error("fair");
if(X(7)[0]||X(7)[1]!==162||BF(5)[0]||BF(5)[1]!==3128)throw Error("lower bound");
```
