# Releasing both Mondrian boundary sizes preserves the shortest bit-11 veto

This answers the boundary question for the **same rival valuation word**. Do not impose the published right or top terminal residues; pin only the two lower origins by translation. The two-variable boundary freedom does not eliminate the constraint. Both the four-tile and the eight-tile contradictions survive. There are exactly four fixed XOR certificates, with support enumerator (z^4+z^8)(1+z^4), and {14,17,18,22} is still the unique shortest. With pinned sizes there were eight, as in [the fixed-terminal census](https://github.com/eliottcassidy2000/math/blob/9c0798add36cfe7e7da9a196d027b6c6a9166e05/research/mondrian-24-all-constant-eleventh-bit-certificates.md).

The free-terminal filtered cycle space uses ordinary incidence in each valuation quotient; **do not identify the terminals**. This gives dimension eight instead of nine. In the disjoint-block description, the six-tile block {1,2,3,20,23,24} is lost and all others remain. The kernel of its polynomial residual map is now spanned by K4 and K12 from the fixed-terminal census. The geometric reason the four-tile proof survives is directly visible in [Littlewood's contact paths](https://github.com/eliottcassidy2000/math/blob/7d4c572c92b344ac0ff3b53c8c89c38aa6b7c481/research/littlewood-mondrian-eleventh-bit-four-tile-contact-path-proof.md): the only terminal value that appears is W, and only mod 128. The first three tile widths sum to W and are already all multiples of 256 for this valuation word. Thus the fixed numerical value 16128 is not needed. The height calculation has no terminal value. The more general question where *both the boundary and the valuation word* vary is not decided by this argument.

Replay of polynomial quotient and cycle space:

```js
const G=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]];
const word=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];
function equations(w){
 let n=0;
 const maps=[14,13].map((s,j)=>Array.from({length:s},(_,v)=>
  Array.from({length:11},(_,b)=>v===0?0n:1n<<BigInt(++n))));
 const base=new Map;
 function insert(x){
  while(x>1n){const j=x.toString(2).length-1;
   if(!base.has(j)){base.set(j,x);return;}
   x^=base.get(j);
  }
  if(x)throw Error("mod-1024 inconsistency");
 }
 function normal(x){
  for(let i=n;i>=1;i--)if(base.has(i)&&((x>>BigInt(i))&1n))x^=base.get(i);
  return x;
 }
 const f=w.map((k,e)=>{
  let q=0n,terms=[];
  for(let s=0;s<2;s++){
   const [u,v]=G[s][e],[a,b]=[maps[s][u],maps[s][v]],d=s===0?k:8-k;
   for(let j=0;j<=d;j++)insert(a[j]^b[j]^BigInt(j===d));
   q^=a[d+1]^b[d+1]^a[d];terms.push([a[d+2]^b[d+2],a[d+1],b[d+1],a[d]]);
  }
  insert(q);return terms;
 });
 const bit=(x,i)=>Boolean(x>>BigInt(i)&1n);
 const support=x=>Array.from({length:n+1},(_,i)=>i).filter(i=>bit(x,i));
 const mon=(i,j)=>{if(i<j)[i,j]=[j,i];return !j||i===j?i:n+1+i*(i-1)/2+j-1;};
 function mul(a,b){
  let x=0n;for(const i of support(a))for(const j of support(b))x^=1n<<BigInt(mon(i,j));return x;
 }
 const pol=f.map(t=>t.reduce((P,values)=>{
  const [d,a,b,z]=values.map(normal);return P^d^mul(a,1n^b)^mul(1n^a^b,z);
 },1n));
 return {n,base,mon,pol,bit};
}
const v=word[0], R=equations(v), req=[];
for(let a=0;a<2;a++) {
 const n=[14,13][a],g=G[a],w=a?v.map(x=>8-x):v;
 for(let k=0;k<=8;k++){
  const p=Array.from({length:n},(_,i)=>i);
  const root=i=>i===p[i]?i:(p[i]=root(p[i]));
  const merge=(i,j)=>p[root(i)]=root(j);

  for(let i=0;i<24;i++)if(w[i]>k)merge(...g[i]);
  const r=Array(n).fill(0);
  for(let i=0;i<24;i++)if(w[i]===k){
    const [u,v]=g[i];r[root(u)]^=1<<i;r[root(v)]^=1<<i;
  }
  req.push(...r.filter(Boolean));
 }
}
const cols=Array.from({length:24},(_,i)=>req.reduce((s,r,j)=>s|((r>>i&1)?1n<<BigInt(j):0n),0n));
let bas=new Map,K=[0];
for(let i=0;i<24;i++){
 let x=cols[i],bit=1<<i;
 while(x&&bas.has(x&-x)){const [y,m]=bas.get(x&-x);x^=y;bit^=m;}
 if(x)bas.set(x&-x,[x,bit]);else K=K.concat(K.map(y=>y^bit));
}
const pop=x=>x.toString(2).replace(/0/g,"").length, to=x=>Array.from({length:24},(_,i)=>i+1).filter(i=>x>>(i-1)&1);
let H={},C=new Set,F=[];
for(let z of K){
 const p=R.pol.reduce((s,x,i)=>s^((z>>i&1)?x:0n),0n), tag=p===0n?0:p===1n?1:2,k=pop(z);
 H[k]??=[0,0,0];H[k][tag]++;C.add(p.toString());
 if(k<=4&&z)F.push([to(z),tag,p.toString(2).replace(/0/g,"").length]);
}
console.log({geometricDim:Math.log2(K.length),polynomialRank:Math.log2(C.size),hist:H,small:F});
```