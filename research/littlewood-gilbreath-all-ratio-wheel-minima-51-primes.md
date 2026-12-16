# Full-mask minimum for all prefix ratios at 51 eighth-power tiling primes

For every prime 17<p<250000 for which 1,…,8 occupy the eight eighth-power cosets distinctly, the exact least number of full width-eight continuations that fill the wheel is **(p−1)/8−1, even when the prefix ratio C/K is free**. There are 51 primes in this range. This extends [the four-prime all-ratio power-sum screen](https://github.com/eliottcassidy2000/math/blob/84f8d114bb9ea179fcd29bcec6ec5e2f78530d6b/research/littlewood-gilbreath-full-wheel-minimum-all-prefix-ratios.md). It uses [Weil's quotient-log carry](https://github.com/eliottcassidy2000/math/blob/cf8b02a146f073d978e74254d75750edfa3ebfe5/research/gilbreath-quotient-log-moments-close-two-equal-ratio-wheel-exceptions.md) across all ratios and [Lagrange's auxiliary-field character](https://github.com/eliottcassidy2000/math/blob/27a280d48c184367b91f9baee5852e1595eda2f8/research/gilbreath-all-prefix-ratios-auxiliary-field-exact-wheel-minima.md) on its remaining survivors. This is an exact synthetic wheel computation, not a consecutive-prime claim.

## Reduction and independent obstructions

Write p−1=8m. For a smaller cover of m−2 arms (fewer are impossible by capacity), the 17 prefix residues must all differ and the new tiles must partition the p−17 holes. If K=0, all arms have the same trace and there are at most 25 total residues; none of these primes is that small. Otherwise recenter at the seam and divide by K, then scan c=C/K. The 16 nonzero stem residues must be balanced, two per coset, since every tile contributes one per coset. The scan finds 16,004 such ratios total.

Fix a primitive root g. In a proposed complement tiling, write each mark's discrete log as c+8z; here c is the mark's class (not the prefix ratio). Let a_c count the marks of each class and T sum all the z. Let E_d be the discrete log of the unique tile entry of class d, and W_r the sum of the quotient logs of the two stem addresses of class r. A tile's output into class r has quotient log z+(c+E_(r−c)−r)/8 modulo m. Therefore
```
T + Σ_c a_c (c+E_(r−c)−r)/8 ≡ m(m−1)/2 − W_r  mod m
Σ_c a_c ≡ m−2 mod m.
```
The least nonnegative representatives of the eight a_c must sum to m−2 **as integers**, since each count lies in [0,m−2]. For example at 6257 the ten coset-balanced ratios yield count sums 3m−2, 4m−2, 5m−2 with multiplicities 2,6,2. At 15377 there are 40 ratios and even the lowest sum is 2m−2. At 22193 the system is singular mod 73, but the consistency equation rejects all 62 balanced ratios. Thus the screen does not assume a unique solution: it keeps every compatible solution modulo each prime power before applying CRT. No computation in this scan hits the guard on the number of free assignments.

Only four count vectors at three ratios survive. For each remaining ratio, use a multiplicative character into a finite field with generator image z. If the tile sum vanishes, the stem sum must vanish too, since the sum of this nontrivial character over the entire nonzero wheel is zero.

| p | C/K | Auxiliary characteristic | z (image of g=3) | Nonzero stem sum | Exact minimum |
|---:|---:|---:|---:|---:|---:|
| 81233 | 57069 | 81233 | 15600 | 10368 | 10153 |
| 137177 | 92864 | 53 | 5 | 47 | 17146 |
| 228353 | 138396 | 228353 | 81935 | 170552 | 28543 |

Finally, normalize to C/K=0, so the stem contains the whole tile −5{1,…,8}. Partition the nonzero wheel by steps in the coset −5H for H the eighth-power subgroup; omit that tile. The remaining m−1 tiles fill every hole. Actual positive even physical marks satisfying both seam inequalities and the masks, with only the target wheel obstructing, are obtained by the CRT and rescaling in [the fixed-ratio tiling construction](https://github.com/eliottcassidy2000/math/blob/321b7e08228542ddc50d983250a85069d761e5c9/research/gilbreath-width-eight-eighth-power-wheel-exact-obstruction-arity.md). The claimed minimum optimizes over ratios, not over allowing alternating masks.

## Replay

```js
function scan(p){
const m=(p-1)/8,L=new Int32Array(p);let g;
for(g=2;g<p;g++){L.fill(-1);let x=1,i=0;for(;i<p-1&&L[x]<0;i++,x=x*g%p)L[x]=i;if(i===p-1)break;}
const e=[];for(let j=1;j<=8;j++)e[L[j]%8]=L[j];
if(e.length!==8||e.filter(Number.isInteger).length!==8)return null;
const A=Array.from({length:8},(_,r)=>[...Array.from({length:8},(_,c)=>(c+e[(r-c+8)%8]-r)/8),1]);A.push([1,1,1,1,1,1,1,1,0]);
function inv(x,m){let a=x,b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}
let r=m, D=[];
for(let q=2;r>1;q++){
 if(r%q)continue;let u=1;while(r%q===0){r/=q;u*=q;}
 const mod=x=>(x%u+u)%u,B=A.map((a,i)=>[...a, ...Array.from({length:9},(_,j)=>+(i===j))].map(mod));
 let rank=0,piv=[];for(let j=0;j<9;j++){
 const k=B.findIndex((a,i)=>i>=rank&&inv(a[j],u));if(k<0)continue;
 [B[k],B[rank]]=[B[rank],B[k]];const v=inv(B[rank][j],u);B[rank]=B[rank].map(x=>mod(x*v));
 for(let i=0;i<9;i++)if(i!==rank){const f=B[i][j];B[i]=B[i].map((x,k)=>mod(x-f*B[rank][k]));}
 piv.push(j);rank++;
 }
 D.push([u,rank,B.map(a=>a.slice(9)),B.map(a=>a.slice(0,9)),piv]);
}
const votes={};let live=[],n=0;
for(let c=0;c<p;c++){
 let x=0, arr=[0];for(let j=0;j<16;j++)arr.push(x=(x+c+(j<8?1-j%2:5))%p);
 const S=new Set(arr.map(y=>(y-x+p)%p));if(S.size!==17)continue;
 const counts=Array(8).fill(0),sums=Array(8).fill(0);
 for(const v of S)if(v){let d=L[v];counts[d%8]++;sums[d%8]+=Math.floor(d/8);}
 if(counts.some(k=>k!==2))continue;
 n++;
 const b=sums.map(t=>m*(m-1)/2-t).concat([m-2]);
 let states=[Array(9).fill(0)],M=1;
 for(const [u,rank,T,B,piv] of D){
  if(!states.length)break;
  const free=Array.from({length:9},(_,i)=>i).filter(i=>!piv.includes(i));if(u**free.length>300000){states=null;break;}
  const q=x=>(x%u+u)%u,br=T.map(a=>q(a.reduce((s,t,j)=>s+t*q(b[j]),0)));
  const good=[],X=Array(9).fill(0),append=j=>{
   if(j<free.length){for(let t=0;t<u;t++){X[free[j]]=t;append(j+1);}return;}
   for(let i=0;i<rank;i++)X[piv[i]]=q(br[i]-free.reduce((s,k)=>s+B[i][k]*X[k],0));
   for(let i=rank;i<9;i++)if(q(br[i]-free.reduce((s,k)=>s+B[i][k]*X[k],0)))return;
   good.push([...X]);
  };append(0);
  const v=inv(M%u,u);states=states.flatMap(A=>good.map(B=>A.map((x,i)=>x+M*q((B[i]-x)*v))));M*=u;
 }
 if(states===null){live.push([c,null]);continue;}
 for(const all of states){
 const sum=all.slice(0,8).reduce((s,x)=>s+x,0);
 votes[(sum+2)/m]=(votes[(sum+2)/m]??0)+1;
 if(sum===m-2)live.push([c,all]);
 }
}
return {p,g,n,ranks:D.map(x=>x.slice(0,2)),votes,live};
}
function pow(x,n,p){let a=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)a=a*x%p;return a}
function family(H){
const S=new Uint8Array(H);for(let i=2;i*i<H;i++)if(!S[i])for(let j=i*i;j<H;j+=i)S[j]=1;
const Q=[];for(let p=25;p<H;p+=8)if(!S[p]&&new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8)Q.push(p);
return Q;
}
const result=family(250000).map(scan);
if(result.length!==51||result.reduce((s,x)=>s+x.n,0)!==16004)throw Error("census");
const live=result.filter(x=>x.live.length).map(x=>[x.p,x.g,x.live.map(t=>t[0])]);
if(JSON.stringify(live)!=='[[81233,3,[57069]],[137177,3,[92864,92864]],[228353,3,[138396]]]')throw Error(JSON.stringify(live));
for(const [p,c,ell,z,want] of [[81233,57069,81233,15600,10368],[137177,92864,53,5,47],[228353,138396,228353,81935,170552]]){
 for(let d=2;d*d<=ell;d++)if(ell%d===0)throw Error("not a field");
 if(z===1||pow(z,p-1,ell)!==1)throw Error("character");
 const tab=new Int32Array(p);for(let x=1,w=1,j=0;j<p-1;j++,x=x*3%p,w=w*z%ell)tab[x]=w;
 let x=0,R=[0];for(let j=0;j<16;j++)R.push(x=(x+c+(j<8?1-j%2:5))%p);
 const E=Array.from({length:8},(_,i)=>tab[i+1]);
 if(E.reduce((s,a)=>s+a,0)%ell||R.slice(0,-1).reduce((s,v)=>s+tab[(v-x+p)%p],0)%ell!==want)throw Error("moment");
}
```
