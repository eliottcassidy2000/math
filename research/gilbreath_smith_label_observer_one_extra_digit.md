# One extra label digit repairs a lie only for the lower-digit target

The [base-digit observer](https://github.com/eliottcassidy2000/math/blob/bdb7dd100d8373d608eb006a282ecc7227f69ccd/research/fermat-gilbreath-smith-four-nine-named-label-observer.md) cannot correct one lie in distinct prime-label reads for either of the [actual Smith-4 and Smith-9 chambers](https://github.com/eliottcassidy2000/math/blob/e48d21a5bbe8b1d1d91a453e0a44a066ce26fcfc/research/gilbreath_actual_consecutive_prime_chambers_with_smith_four_and_nine.md). One extra label digit repairs both, **if the target still asks only whether the divided tie vanishes mod p**. If the stronger target asks for vanishing mod p², one lie is impossible again, even with every name and adaptive queries.

Let h be a half-gap vector mod p² satisfying the raw equality matrix B mod p². Read named prime labels reconstructed from a starting unit by increments 2h_i; use mod 8 at p=2 and mod 9 at p=3, and require every label to be a unit at the marked prime. Let b be the divided equality row in the source. The two targets are b·h=0 mod p and mod p², respectively. Inputs are finite residue aliases, not a claim that all such vectors come from primes.

| chamber | target | minimum clean fixed reads | one erasure, fixed | one lie, fixed | full opposite distance |
|---|---|---:|---:|---:|---:|
| Smith 4 | mod 2 | 2 | 4 | 8 | 3 |
| Smith 4 | mod 4 | 3 | 6 | impossible | 2 |
| Smith 9 | mod 3 | 2 | 4 | 6 | 4 |
| Smith 9 | mod 9 | 3 | 5 | impossible | 2 |

Optimal one-lie banks for the lower target include {0,1,2,3,4,5,6,7} at p=2 and {0,1,5,8,11,12} at p=3. The census has 1,024 and 2,430 input profiles, respectively. The bank counts are exact, not adaptive upper bounds presented as optima. A bank corrects one wrong answer if every opposite-verdict disagreement set meets it at least three times.

## The obstruction repeats at every precision

For any k≥2 take the all-one prime-label word and perturb its half-gaps by p^(k−1)v. At p=2 take v_j=1 on indices 4,5,6,7 and zero elsewhere; at p=3 take only v_10=1. In both chambers Bv vanishes mod p and b·v does not. Thus the perturbed word passes all raw equations mod p^k but switches the verdict of the full mod-p^k divided-tie target. Every label is still a unit because the perturbation is in a higher digit. The prefix sums of v are nonzero mod p at exactly two label names: 5,7 at p=2 and 11,12 at p=3. Accordingly, even reading all labels at their natural precision (mod 2^(k+1) for p=2, mod p^k for p odd) has opposite-verdict distance at most two. One wrong named read can make these worlds agree, no matter the adaptive policy. This shows why higher precision should not be conflated with a stronger decision target.

```js
function prof(o,k){const p=o.p,q=p**k,n=o.H.length, mod=(x,m=q)=>(x%m+m)%m,D=o.B.map(v=>v.map(x=>mod(x))), cols=[];
 let r=0;for(let j=0;j<n;j++){let i=r;while(i<D.length&&D[i][j]%p===0)i++;if(i===D.length)continue;[D[i],D[r]]=[D[r],D[i]];let inv=1;while(mod(inv*D[r][j])!==1)inv++;
 D[r]=D[r].map(x=>mod(x*inv));for(let l=0;l<D.length;l++)if(l!==r){let f=D[l][j];D[l]=D[l].map((x,i)=>mod(x-f*D[r][i]));}cols.push(j);r++;}
 const free=Array.from({length:n},(_,i)=>i).filter(i=>!cols.includes(i)), u=Array(n).fill(0),out=[];
 if(D.slice(r).some(row=>row.some(Boolean)))throw Error("not allowed depth here");
 function visit(i){if(i<free.length){for(let v=0;v<q;v++){u[free[i]]=v;visit(i+1);}return;}
 for(let a=0;a<r;a++)u[cols[a]]=mod(-free.reduce((z,j)=>z+D[a][j]*u[j],0));
 let b=mod(o.b.reduce((z,x,i)=>z+x*u[i],0));
 for(let s=0;s<(p===2?2*q:q);s++)if(s%p){let X=[s];for(const v of u)X.push(mod(X.at(-1)+2*v,p===2?2*q:q));if(X.every(x=>x%p))out.push([X,u.slice(),b]);}
 }visit(0);return out;
}
function banks(out,f,k){let n=out[0][0].length,t=new Set();const good=out.filter(f),bad=out.filter(v=>!f(v));for(const g of good)for(const b of bad){let z=0;for(let i=0;i<n;i++)if(g[0][i]!==b[0][i])z|=1<<i;t.add(z);} const pop=z=>{let n=0;while(z){z&=z-1;n++;}return n;};const ds=[...t].sort((a,b)=>pop(a)-pop(b)), ans=[];for(let d=1;d<=3;d++){let cnt=0,best=n+1,example=null;if(pop(ds[0])>=d)for(let s=0;s<(1<<n);s++){let b=pop(s);if(b>best||ds.some(z=>pop(z&s)<d))continue;if(b<best){best=b;cnt=0;example=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);}cnt++;}ans.push([best===n+1?null:best,cnt,example]);}
 const g=good.find(g=>bad.some(b=>g[0].reduce((z,x,i)=>z+(x!==b[0][i]),0)===pop(ds[0])));const b=bad.find(b=>g[0].reduce((z,x,i)=>z+(x!==b[0][i]),0)===pop(ds[0]));return {N:out.length,good:good.length,ans,min:pop(ds[0]),pair:[g,b]};}
const packets=[{"p":2,"H":[9,6,3,7,14,1,14,1,5],"B":[[-1,2,-1,0,0,0,0,0,0],[0,0,0,0,-1,0,1,0,0],[0,0,0,0,0,1,0,-1,0],[0,-3,-3,10,-3,-1,0,0,0],[0,0,1,-4,1,2,1,0,-1],[0,-3,-11,30,-11,-5,0,0,0]],"b":[0,-3,-5,15,-5,-2,0,0,0]},{"p":3,"H":[1,5,1,6,14,6,9,1,9,5,4,5],"B":[[1,0,-1,0,0,0,0,0,0,0,0,0],[0,0,0,1,0,-1,0,0,0,0,0,0],[0,0,0,0,0,0,-1,0,1,0,0,0],[0,0,0,0,0,0,0,0,0,-1,0,1],[0,0,0,0,-1,1,1,-1,0,0,0,0],[0,-3,-1,5,-1,0,0,0,0,0,0,0],[0,0,0,0,-1,1,1,-1,0,0,0,0],[0,3,-4,5,-1,0,-3,0,0,0,0,0],[0,-1,0,1,-1,0,1,-1,0,1,0,0],[0,0,-1,2,-1,-2,0,1,3,-5,3,0]],"b":[0,-1,-1,3,-2,0,1,-1,1,-1,1,0]}];
const got=packets.map(o=>{
 const A=prof(o,2);
 return [o.p,...[banks(A,v=>v[2]%o.p===0),banks(A,v=>v[2]===0)].map(a=>[a.N,a.good,a.ans.map(v=>v[0]),a.min])];
});
if(JSON.stringify(got)!==JSON.stringify([[2,[1024,512,[2,4,8],3],[1024,256,[3,6,null],2]],[3,[2430,1458,[2,4,6],4],[2430,486,[3,5,null],2]]]))throw Error("bank census");
for(const o of packets){
 const n=o.H.length, v=Array(n).fill(0);
 if(o.p===2){for(let j=4;j<=7;j++)v[j]=1;}else v[10]=1;
 const dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
 if(o.B.some(row=>dot(row,v)%o.p===0?false:true)||dot(o.b,v)%o.p===0)throw Error("top digit");
 let a=0,k=0;for(const d of v){a=(a+d)%o.p;if(a)k++;}
 if(k!==2)throw Error("top digit support");
}
```
