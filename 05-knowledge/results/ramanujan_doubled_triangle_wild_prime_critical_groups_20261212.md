# The doubled triangle at 2 and 3: critical groups in every elementary deck rank

The tame [positive-rank](https://github.com/eliottcassidy2000/math/commit/d09f45ba3458b9d5d99abf32536aa5e73eda100d) and [quartic ruling](https://github.com/eliottcassidy2000/math/commit/9e39a5a2c1afe93ef0b0607ae1135c9d343a0131) formulas omit the two primes dividing the base cofactor 12. Here is the exact wild-prime dictionary for **all elementary-abelian decks of rank 1–4 at p=2 or 3**, with a rule for the remaining primary factors. In rank two the binary groups can contain factors of order 32 and the ternary groups factors of order 27, so the tame p² exponent bound does not survive.

Voltage banks are (0,a) on 0→1, (c,d) on 1→2, and (0,b) on 0→2. The columns a,b,c,d are deck vectors; their coordinate row space determines the marked connected cover up to deck coordinates. There are no ranks above four. Each tuple below lists the multiplicities of p,p²,p³,…, with the number of marked row spaces after the colon.

| Deck prime and rank | Primary group multiplicities : number |
|--|--|
| 2,1 | (2,0,0,1):6; (2,0,1):6; (1,0,2):2; (4,1):1 |
| 2,2 | (2,1,0,0,2):12; (0,2,2,0,1):12; (2,1,0,2):4; (4,0,1,2):3; (4,0,3):3; (2,0,5):1 |
| 2,3 | (1,0,5,1,0,2):8; (4,2,0,1,4):3; (0,4,4,1,2):3; (4,2,0,5):1 |
| 2,4 | (2,0,10,2,1,4):1 |
| 3,1 | (4):6; (0,1):27; (2,1):3; (2,2):4 |
| 3,2 | (1,4):54; (1,2,2):36; (2,2,1):27; (5,3,2):4; (3,5,2):6; (4,4,1):3 |
| 3,3 | (7,5,3,2):12; (8,4,4,1):9; (7,3,5,2):18; (7,7,7,4):1 |
| 3,4 | (26,8,7,7,4):1 |

In particular, **even the entire multiset of directional determinant values does not determine the wild Smith factors**. The marked ternary planes with raw rows (1000,0122) and (1001,0011) both have determinant multiset {24,36,42,42}, but their 3-primary tuples are (2,2,1) and (1,4), respectively.

## Exact calculation at the deck prime

Enumerate the unique RREF basis of each subspace of the four-slot voltage row space. For each marking, build the reduced integer Laplacian, deleting one of the 3p^r lifted vertices. At each precision p^h, remove unit pivots by invertible row and column elimination; divide the remaining all-p-divisible block by p and repeat. A fully removed matrix certifies every factor independently of uncomputed higher digits. The replay uses precision 2^16 or 3^10; all integer arithmetic in it stays exact.

The independent Kirchhoff check uses character packets. The nontrivial 3×3 determinant D is invariant under character inversion; at these two primes it is an integer. For p=2 it is 32,48,64; for p=3 it is 24,36,42,51,54. The trivial block has nonzero eigenvalue product 36 and there are 3p^r vertices. Thus the size is 12/p^r times the product of D^(p−1) over projective directions. This agrees with the Smith valuation on every marking.

## All other primary factors

At a prime l distinct from the deck prime, Fourier splitting over the unramified character algebra is integral, since p^r is a unit there. The trivial component contributes the corresponding part of Z/2 ⊕ Z/6.

- For a binary deck, each D=48 direction adds one Z/3; there are no other away-from-deck contributions.
- For a ternary deck, each D=42 direction adds two Z/7 and each D=51 direction two Z/17. In either case D has valuation one, giving one factor per degree-one character or two factors on the degree-two unramified packet.
- For the 2-part of a ternary deck, if at least one bank contains unequal character values, its twisted off-diagonal entry has norm 1 and the corresponding 2×2 principal minor is 15, a unit. The direction therefore adds two copies of Z/(2^v), where v is the 2-adic valuation of D (nothing for v=0). If all three banks contain equal values, the direction is the line (0,0,1,1); then D=24 and the entire block is twice an invertible matrix over the quadratic unramified ring. It contributes six copies of Z/2 instead of two copies of Z/8.

These rules, plus the local replay for the marked row space, give the whole critical group on any small-prime elementary deck. The table counts marked row spaces, not distinct graphs up to unmarked isomorphism.

```js

function run(p,r){
 const n=p**r,lim=p===2?16:10,mod=x=>(x%p+p)%p;
 const digits=Array.from({length:n},(_,x)=>Array.from({length:r},(_,j)=>Math.floor(x/p**j)%p));
 const product=(a,b)=>mod(a.reduce((s,t,i)=>s+t*b[i],0));
 const shift=(x,o)=>digits[x].reduce((s,t,i)=>s+mod(t+o[i])*p**i,0);
 const Q=Array.from({length:4},(_,k)=>Array.from({length:p**4},(_,x)=>Math.floor(x/p**k)%p));
 const views=[];
 for(let j=1;j<p**4;j++){const a=Q.map(s=>s[j]);if(a.find(Boolean)===1)views.push(a);}
 const val=k=>{let v=0;if(!k)throw Error("zero");while(k%p===0){k/=p;v++;}return v;};
 function scalar([a,b,c,d]){
  const ord=k=>mod(k)===0?2:p===2?-2:-1;
  let t=64;const L=[[0,a],[c,d],[0,b]];
  for(const X of L)for(const x of X)for(const y of X)t-=2*ord(x-y);
  for(const x of L[0])for(const y of L[1])for(const z of L[2])t-=ord(x+y-z);
  return t;
 }
 function group(rows){
  const C=Array.from({length:3*n-1},()=>new Int32Array(3*n-1)), size=C.length;
  for(let i=0;i<size;i++)C[i][i]=4;
  const mark=[0,1,2,3].map(i=>rows.map(x=>x[i]));
  const zero=Array(r).fill(0);
  for(const [a,b,o] of [[0,1,zero],[0,1,mark[0]],[0,2,zero],[0,2,mark[1]],[1,2,mark[2]],[1,2,mark[3]]])
   for(let x=0;x<n;x++){const u=a*n+x,v=b*n+shift(x,o);if(u<size&&v<size){C[u][v]--;C[v][u]--;}}
  let q=p**lim,j=0,d=0;
  const ex=[];
  const norm=x=>(x%q+q)%q;
  function inv(a){
   let b=q, u=1,v=0;
   while(b){let t=Math.floor(a/b);[a,b]=[b,a-t*b];[u,v]=[v,u-t*v];}
   if(a!==1)throw Error("unit");return norm(u);
  }
  for(const row of C)for(let i=0;i<size;i++)row[i]=norm(row[i]);
  while(j<size&&q>1){
   while(j<size){
    let a=-1,b=-1;
    for(let u=j;u<size&&a<0;u++)for(let v=j;v<size;v++)if(C[u][v]%p){a=u;b=v;break;}
    if(a<0)break;
    [C[a],C[j]]=[C[j],C[a]];
    for(let k=j;k<size;k++)[C[k][b],C[k][j]]=[C[k][j],C[k][b]];
    const R=C[j],z=inv(R[j]);for(let k=j+1;k<size;k++)R[k]=norm(R[k]*z);
    for(let i=j+1;i<size;i++){const V=C[i],u=V[j];if(!u)continue;
      for(let k=j+1;k<size;k++)V[k]=norm(V[k]-u*R[k]);V[j]=0;
    }
    if(d)ex.push(d);j++;
   }
   for(let i=j;i<size;i++)for(let k=j;k<size;k++)C[i][k]/=p;
   q/=p;d++;
  }
  if(j!==size)throw Error("short precision");
  return ex;
 }
 const table={}, packets={}, witnesses={};let count=0;
 function finish(rows){
  let v=val(12)-r;const D={};
  for(const d of digits)if(d.find(Boolean)===1){
   const g=Array.from({length:4},(_,i)=>product(d,rows.map(x=>x[i])));
   const t=scalar(g);v+=(p-1)*val(t); D[t]=(D[t]||0)+1;
  }
  const ex=group(rows);if(ex.reduce((a,b)=>a+b,0)!==v)throw Error(JSON.stringify({p,r,rows,ex,v,D}));
  const e=Array.from({length:Math.max(...ex)+1},(_,j)=>ex.filter(x=>x===j).length).slice(1);
  const k=e.join(",");table[k]=(table[k]||0)+1;witnesses[k]??=rows.map(x=>x.join("")).join("/");
  const u=JSON.stringify(D);(packets[u]??={})[k]=((packets[u]??{})[k]||0)+1;count++;
 }
 function pivot(prefix){
   if(prefix.length<r){for(let k=(prefix.at(-1)??-1)+1;k<4;k++)pivot([...prefix,k]);return;}
   const rows=prefix.map(i=>Array.from({length:4},(_,j)=>+(i===j)));
   const slots=prefix.flatMap((k,i)=>Array.from({length:4},(_,j)=>j).filter(j=>j>k&&!prefix.includes(j)).map(j=>[i,j]));
   function free(k){if(k===slots.length){finish(rows);return;}
    const [i,j]=slots[k];for(let x=0;x<p;x++){rows[i][j]=x;free(k+1);}
   }
   free(0);
 }
 pivot([]);
 return {count,table,witnesses,packets};
}
const out={};for(const p of [2,3])for(const r of [1,2,3,4])out[p+","+r]=run(p,r);
const expect={"2,1":{"2,0,0,1":6,"2,0,1":6,"1,0,2":2,"4,1":1},"2,2":{"2,1,0,0,2":12,"0,2,2,0,1":12,"2,1,0,2":4,"4,0,1,2":3,"4,0,3":3,"2,0,5":1},"2,3":{"1,0,5,1,0,2":8,"4,2,0,1,4":3,"0,4,4,1,2":3,"4,2,0,5":1},"2,4":{"2,0,10,2,1,4":1},"3,1":{"4":6,"0,1":27,"2,1":3,"2,2":4},"3,2":{"1,4":54,"1,2,2":36,"2,2,1":27,"5,3,2":4,"3,5,2":6,"4,4,1":3},"3,3":{"7,5,3,2":12,"8,4,4,1":9,"7,3,5,2":18,"7,7,7,4":1},"3,4":{"26,8,7,7,4":1}};
for(const k of Object.keys(expect))if(JSON.stringify(out[k].table)!==JSON.stringify(expect[k]))throw Error(k);
const h=out["3,2"].packets['{"24":1,"36":1,"42":2}'];
if(h["1,4"]!==6||h["2,2,1"]!==12)throw Error("determinant twins");
console.log(JSON.stringify(out,null,2));

```
