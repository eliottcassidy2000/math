# At six arc errors, trusted face reads save an adaptive step

An unknown labelled Paley(7) arc board supplies a corrupted board. One adaptive trusted read asks either an original arrow or whether an original triple was cyclic; the trusted face is not obtained from the corrupted arrows. The sharp worst-case clean budgets (arrows only, faces only, mixed) are:

| Radius r | Exactly r | At most r |
|---:|---:|---:|
| 3 | (2,2,2) | (2,2,2) |
| 4 | (2,2,2) | (3,3,3) |
| 5 | (4,4,4) | (4,4,4) |
| 6 | **(6,5,5)** | **(6,5,5)** |

The adaptive saving first appears at radius six, whereas [Hadamard's fixed-bank saving](https://github.com/eliottcassidy2000/math/blob/503017fd4826db807d4a435aa5194321611ec5a9/research/hadamard-paley7-fixed-arc-and-face-read-frontiers.md) already occurs at radius three. This extends [Gauss's exact-radius arc comparison](https://github.com/eliottcassidy2000/math/blob/f187d53bccde4521a2859667da3072e186ac154e/research/gauss-paley7-radius-four-five-adaptive-versus-fixed.md). No error is allowed in a trusted read.

There is a short arrow-only lower certificate at radius six. Encode the observed board as 85298 in the lexicographic edge register (bit 0 means 01, value 1 means the lower label points to the higher). For exactly six errors there are 21 candidates. After every possible first arrow query, choose its larger child of size 15. No second arrow query splits that child better than 6/9, so three subsequent binary questions are insufficient. With at most six errors the same observation has 22 candidates; the larger first child has size 16, and the best second split is 6/10. These candidate counts alone already require five questions even with unrestricted query types.

## Exact upper-bound replay

Reduce the 2²¹ observed boards by physical relabelling and global converse. Both operations preserve all three query types (negating a trusted arrow answer does not change the depth). There are 272 representatives. For each candidate set and query menu, a set can be resolved in t questions iff either it is a singleton or one allowed query yields two sets resolvable in t−1. The recurrence below is exhaustive; the bound on child size just prunes branches.

```js
const E=[],T=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){E.push([i,j]);for(let k=j+1;k<7;k++)T.push([i,j,k]);}
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const bc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const all=[],AF=new Map();
function perm(p,u){
 if(u.length){for(const x of u)perm(p.concat(x),u.filter(y=>y!==x));return;}
 const A=(i,j)=>[1,2,4].includes((p[j]-p[i]+7)%7);
 let a=0,f=0n,flip=0,pi=[];
 E.forEach(([i,j],k)=>{
  if(A(i,j))a|=1<<k;
  const x=p[i],y=p[j],t=E.findIndex(([l,h])=>l===Math.min(x,y)&&h===Math.max(x,y));pi.push(t);
  if(x>y)flip|=1<<t;
 });
 T.forEach(([i,j,k],l)=>{if(A(i,j)===A(j,k)&&A(j,k)===A(k,i))f|=1n<<BigInt(l);});
 AF.set(a,BigInt(a)|(f<<21n));all.push([pi,flip]);
}
perm([],[0,1,2,3,4,5,6]);
const U=(1<<21)-1,visited=new Uint8Array(U+1),obs=[];
for(let w=0;w<=U;w++)if(!visited[w]){
 obs.push(w);
 for(const [pi,flip] of all){
  let v=flip;for(let b=w;b;b&=b-1)v^=1<<pi[31-Math.clz32(b&-b)];
  visited[v]=visited[v^U]=1;
 }
}
if(obs.length!==272||AF.size!==240)throw Error("orbits");
function depth(C,lo,hi){
 const n=C.length;if(n<=1)return 0;
 const all=(1n<<BigInt(n))-1n, Q=new Set(),memo=new Map();
 for(let j=lo;j<hi;j++){
  let q=0n;for(let i=0;i<n;i++)if(C[i]>>BigInt(j)&1n)q|=1n<<BigInt(i);
  if(q&&q!==all)Q.add(q<all-q?q:all-q);
 }
 function ok(M,d){
  if((M&(M-1n))===0n)return true;
  if(!d||bc(M)>2**d)return false;
  const key=(M<<5n)|BigInt(d);if(memo.has(key))return memo.get(key);
  for(let x of Q){x&=M;if(!x||x===M)continue;const y=M^x;
   if(Math.max(bc(x),bc(y))<=2**(d-1)&&ok(x,d-1)&&ok(y,d-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 for(let d=Math.ceil(Math.log2(n));d<n;d++)if(ok(all,d))return d;
 return Infinity;
}
const rows=[];
for(const bounded of [false,true])for(let r=3;r<=6;r++){
 const max=[0,0,0];
 for(const w of obs){
  const C=[...AF].filter(([a])=>bounded?pc(w^a)<=r:pc(w^a)===r).map(([,m])=>m);
  [[0,21],[21,56],[0,56]].forEach(([lo,hi],j)=>max[j]=Math.max(max[j],depth(C,lo,hi)));
 }
 rows.push(max);
}
if(String(rows)!=="2,2,2,2,2,2,4,4,4,6,5,5,2,2,2,3,3,3,4,4,4,6,5,5")throw Error(rows);
console.log(rows);
```

## The remaining radii and the opposite saving at bounded radius seven

| Radius r | Exactly r | At most r |
|---:|---:|---:|
| 7 | (5,5,5) | **(6,7,6)** |
| 8 | (6,6,6) | (7,7,7) |
| 9 | (6,6,6) | (7,7,7) |
| 10 | (7,7,7) | (8,8,8) |

At **at most seven**, arrows now save a step relative to faces; mixing never improves on the cheaper pure menu in this worst-case table. At radius 0,1,2 all budgets are zero because the minimum arc distance is six. Complementing the observed 21-bit word changes exact radius r to 21−r for the same original, so the exact-radius table is complete. In the bounded model with r≥11, face-only repair is impossible: choose the observed word between a Paley original and its converse at distances 10 and 11. They have identical trusted face bits. Arrow-only and mixed budgets for all r≥10 are eight, even without an observation: the 240 originals are distinguishable by the same adaptive recurrence in eight arrow reads; bounded radius ten already forces eight.

To replay, change the outer radius loop to 7 through 10 and compare the rows to `5,5,5,6,6,6,6,6,6,7,7,7,6,7,6,7,7,7,7,7,7,8,8,8`. Finally `depth([...AF.values()],0,21)` is eight.
