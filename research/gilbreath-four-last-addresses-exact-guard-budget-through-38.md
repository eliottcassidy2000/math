# Four distinct last-address reads reach 41 mask bits with three guard exclusions

The [four-address bank through width 24](https://github.com/eliottcassidy2000/math/blob/fa11824987ff1c8d733c4b0e77c3173deefc1330/research/heraclitus-gilbreath-distinct-four-addresses-through-24-and-fault-ceiling.md) first breaks at width **26** when no factors are excluded. Changing a few guards repairs it through width **41**, still with four fixed distinct addresses. These are exact integer reports, or residues modulo one common sufficiently large integer. The [three-read obstruction](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md) then makes four reads optimal from widths 8 to 41, even if three reads could use feedback. The exclusions below are minimal for the **specific last four addresses**, not for other address sets or feedback.

Index sites from the small-factor end, i=0,…,M−1. Name the rows a=1,2,3,4; an included factor is 4i+a, an excluded factor is 1. A fixed bank corrects one arbitrary bad report iff each of its six row pairs distinguishes every mask.

| Width | Minimum exclusions | Bank for the upper width |
|---|---:|---|
| Up to 25 | 0 | all factors retained |
| 26–31 | 1 | row 2 excludes site 3 |
| 32–34 | 2 | row 2 excludes sites 8 and 19 |
| 35–41 | 3 | row 2 excludes 7; row 4 excludes 3 and 11 |

At width 26, rows 2 and 4 collide on the five-site masks `{3,8,12,13,19}` and `{4,6,7,17,25}` already as integers. No reporting modulus repairs those two untouched rows. At width M a common modulus (1+(4M)^M) preserves every report exactly; its optimal size is not asserted.

## Exact replay without enumerating all masks

Two masks collide on a pair iff their difference is a nonzero ternary vector in the kernel of the prime-valuation matrix of its two factor lists. A valuation with more weight in one column than in all other remaining columns combined forces that coordinate to vanish. Strip these columns repeatedly. For widths at most 41 the total weight of each row is below 1009 (it is at most (M\log_2(4M))); solving the ternary kernel over the prime field of order 1009 is therefore equivalent to the integer equations. Enumerate only ternary values of free coordinates in row-reduced form and require the pivots to be ternary too.

To prove the lower exclusion budgets, take a current collision. Any successful extension newly excludes a factor in one of its two rows and in the symmetric difference of the masks. Branch only on those choices. One site cannot be excluded in two rows, since flipping just that bit would be invisible there. Site 0 is already invisible in row 1, so no other row may exclude it. The boundary checks suffice because restricting to the first m small-factor sites preserves the four row formulas.

```js
function core(M,a,b,exc={}){
 const ps=[];for(let v=2;v<=4*M;v++)if(!ps.some(p=>v%p===0))ps.push(v);
 const rows=[a,b].flatMap(r=>ps.map(p=>Array.from({length:M},(_,i)=>{let y=exc[r]?.includes(i)?1:4*i+r,v=0;while(y%p===0){v++;y/=p;}return v;})));
 const active=new Set(Array.from({length:M},(_,i)=>i));let change=true;
 while(change){change=false;
  for(const R of rows){let sum=0;for(const j of active)sum+=R[j];
   for(const j of active)if(2*R[j]>sum){active.delete(j);change=true;break;}
  }
 }
 const I=[...active];return {I,rows:rows.map(r=>I.map(i=>r[i])).filter(r=>r.some(Boolean))};
}
function exact(M,a,b,exc={}){
 const {I,rows}=core(M,a,b,exc);if(!I.length)return null;
 const p=1009,n=I.length,P=[];
 const mod=v=>(v%p+p)%p, inv=Array(p).fill(1);
 for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
 for(let c=0;c<n;c++){
  const r=rows.findIndex((R,i)=>i>=P.length&&R[c]);if(r<0)continue;
  const k=P.length;[rows[k],rows[r]]=[rows[r],rows[k]];
  const T=rows[k],z=inv[T[c]];for(let j=c;j<n;j++)T[j]=mod(T[j]*z);
  for(let i=0;i<rows.length;i++)if(i!==k&&rows[i][c]){
   const U=rows[i],s=U[c];for(let j=c;j<n;j++)U[j]=mod(U[j]-s*T[j]);
  }
  P.push(c);
 }
 const F=I.map((_,i)=>i).filter(i=>!P.includes(i)), y=P.map(()=>0),z=I.map(()=>0);
 function go(i,non){
  if(i===F.length){
   if(!non)return false;
   for(let j=0;j<P.length;j++){
    const u=mod(-y[j]);if(u!==0&&u!==1&&u!==p-1)return false;z[P[j]]=u===p-1?-1:u;
   }
   return true;
  }
  const c=F[i];for(let s of [0,1,-1]){
   z[c]=s;for(let j=0;j<P.length;j++)y[j]+=s*rows[j][c];
   if(go(i+1,non||s))return true;
   for(let j=0;j<P.length;j++)y[j]-=s*rows[j][c];
  }return false;
 }
 return go(0,false)?[I.filter((_,i)=>z[i]===-1),I.filter((_,i)=>z[i]===1)]:null;
}
function bad(M,E) {
 for(let a=1;a<=4;a++)for(let b=a+1;b<=4;b++) {
  const r=exact(M,a,b,E);if(r)return [a,b,r];
 }
 return null;
}
function repair(M,E,k) {
 const w=bad(M,E);if(!w)return E;if(!k)return null;
 const [a,b,[L,R]]=w;
 for(const u of [a,b])for(const j of [...L,...R]){
  if([1,2,3,4].some(v=>E[v]?.includes(j))||(u>1&&j===0))continue;
  const r=repair(M,{...E,[u]:[...(E[u]??[]),j]},k-1);
  if(r)return r;
 }
 return null;
}
for(const [M,E] of [[25,{}],[31,{2:[3]}],[34,{2:[8,19]}],[41,{2:[7],4:[3,11]}]])
 if(bad(M,E))throw Error('bank '+M);
for(const [M,k] of [[26,0],[32,1],[35,2]])
 if(repair(M,{},k))throw Error('smaller guard budget '+M);
const U=[3,8,12,13,19],V=[4,6,7,17,25];
for(const a of [2,4]){
 const product=A=>A.reduce((x,i)=>x*BigInt(4*i+a),1n);
 if(product(U)!==product(V))throw Error('first collision');
}
```

The guard exclusions concern an abstract mask oracle. They do not assert that primes realize the masks or give the cap and reentry estimates needed for Gilbreath.

## A width ceiling for any four fixed distinct addresses

At **width 305 or higher**, no four fixed distinct-address reads can correct one wrong report, even with arbitrary guards, mixed moduli, or exact integer replies. Flipping only site 0 must change three reports. Only the last three addresses can do so, hence rows 2 and 4 are mandatory irrespective of the fourth address. Their pair must be injective.

Use only those sites (i=m-1), (1\le m\le305), where (2m-1) has no prime factor above 149 and (m) has no prime factor above 73. Set all other input bits to zero. There are 171 such sites. In each row every possible output divides the product of its **unguarded** factors over these sites, even after arbitrary guard choices. If (e) runs over prime exponents in both unguarded totals, the pair alphabet has at most `prod(e+1)` symbols. This number is strictly below (2^{171}), by the exact check below, so some pair of inputs collides. Reducing either report modulo anything cannot remove the collision. The same low-factor sites embed unchanged into every larger width. This is a ceiling, not a claim of failure at every width above 41.

```js
const factor=n=>{
  const L=[];
  for(let p=2;p<=n;p++)while(n%p===0){L.push(p);n/=p;}
  return L;
};
const A=new Map(),B=new Map();let count=0;
for(let m=1;m<=305;m++){
 const u=factor(2*m-1),v=factor(m);
 if((u.at(-1)??1)>149 || (v.at(-1)??1)>73)continue;
 count++;
 for(const p of [2,...u])A.set(p,(A.get(p)??0)+1);
 for(const p of [2,2,...v])B.set(p,(B.get(p)??0)+1);
}
const bound=[...A.values(),...B.values()].reduce((s,e)=>s*BigInt(e+1),1n);
if(count!==171 || bound >= (1n<<BigInt(count)))throw Error('alphabet bound');
```

[An independent computation](https://github.com/eliottcassidy2000/math/blob/aca76ce9eedb2ad76a9a7c5217d58983af7a5c92/research/gilbreath-four-last-addresses-sharp-guard-omission-thresholds.md) finds a different three-exclusion bank through 41 and needs four exclusions at 42. The width-305 ceiling is for all guards and all fourth addresses, rather than a particular guard budget.
