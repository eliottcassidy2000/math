# Cycle-walk wheel: exact next-to-top depths for caps 5, 8 and 11

For positive half-gap tapes at attained cap `H=5,8,11`, the exact largest depth at which a tape can be admissible at every prime and still have apex `H-2` is **30, 33, 64**, respectively. This is a statement about offset admissibility, not occurrence on consecutive primes.

| Attained half-gap cap | Odd wheel | Longest wheel walk (number of gaps) | Max. depth with hot apex on this wheel | Max. depth at all primes | Best smaller endpoint distance at that depth |
|---:|---:|---:|---:|---:|---:|
| 5 | 1155 | 41 | 40 | 30 | 2 |
| 8 | 1155 | 59 | 56 | 33 | 0 |
| 11 | 15015 | 162 | 156 | 64 | 5 |

The phase-marked numbers of surviving tapes at those three all-prime depths are 2, 2 and 36. A tape with multiple phases on the *displayed wheel* contributes once per phase, not once per tape. The deeper cap-8 survivors necessarily hit the cap at an endpoint; height alone does not buy a positive balanced endpoint score.

## Proof and certificate

The [attained-cap mod-three classification](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md) says that for cap `H=2 mod 3`, at depth at least two, near-top admissible half-gaps must follow the cycle `1,2,...,H,1`. Its first differences have just two values, 1 and H−1. The latter occurs on the seam `{1,H}`. The apex is `H-2` exactly when the seam bits at submasks of `n-1` XOR to 1, by Lucas' theorem. The submask set is invariant under reversing the edge order, since complementing within `n-1` permutes its submasks.

Keep the named wheel state `(g,a)`, with current gap `g` and its left prime position in half units `a mod W`. Allow the state only if `a,a+g` are units. An edge to the next gap `h` has next phase `a+g`, and requires `h` to be a cycle neighbor. This retains the exact shared phase at every gap, in contrast to unrelated flank phases. The graph is acyclic at the three displayed wheels: topological deletion consumes respectively 855, 1422 and 22242 allowed states. The graph does not yet read the apex. A second dynamic program propagates two possible suffix parities, toggling only at a Lucas-marked seam edge. It enumerates precisely the phase-marked hot paths from longest to shortest and rejects a path if any other odd prime fills all its prefix-offset residues. Primes beyond the number of sites cannot fill every residue, and doubling half offsets handles 2. Thus the longest surviving length certifies the all-prime maximum, while the witnesses supply attainment.

This separates three things: cycle adjacency, the transported prime-phase mark, and the apex parity read. The sharp [monotone ramp test](https://github.com/eliottcassidy2000/abstract-structures/blob/c5cc66a6f09b8bdb9d4d01975e13e70e71f3cc6f/abstract-concepts/gilbreath-cycle-ramp-only-mod5-obstruction.md) controls a named family; the state search includes all bounces and multiple seam crossings, including the depth-64 witness.

## Actual primes

The separate sieve uses every consecutive prime pair through its stated numerical limit. It follows only cycle walks, tests the same Lucas condition for every prefix, and independently folds the attaining genuine prime blocks in integers. The classification makes this exhaustive for the stated attained caps and positive depths at least two, not a search through a selected family of monotone ramps. A finite census is not an all-start exclusion.

All blocks were wholly below 200 million and start above 3. The first start attaining each observed maximum and the number attaining it are:

| Cap | Greatest observed depth | First start | Number at that depth |
|---:|---:|---:|---:|
| 5 | 10 | 21,557 | 2 |
| 8 | 8 | 5,344,201 | 3 |
| 11 | 8 | 56,398,987 | 1 |
| 14 | 11 | 55,793,911 | 1 |
| 17 | 7 | 14,710,981 | 5 |
| 20 | 8 | 37,091,581 | 2 |
| 23 | 7 | 80,372,681 | 1 |

At cap 14 the unique depth-11 block is `55793911,55793917,55793921,55793923,55793951,55793953,55793957,55793963,55793971,55793981,55793993,55794007,55794019`. It has apex 12.

## Standalone JavaScript replay

```js
function dig(H,W){
const N=W*H,good=new Uint8Array(W),ok=new Uint8Array(N),deg=new Uint8Array(N),dp=new Int32Array(N),queue=new Int32Array(N);
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a};
for(let a=0;a<W;a++)good[a]=+(gcd(a,W)===1);
const state=(g,a)=>(g-1)*W+a;
for(let g=1;g<=H;g++)for(let a=0;a<W;a++)if(good[a]&&good[(a+g)%W])ok[state(g,a)]=1;
let total=0,edges=0;
function out(x,f){const g=1+((x/W)|0),a=(x%W+g)%W;for(let h of [g>1?g-1:H,g<H?g+1:1]){const y=state(h,a);if(ok[y])f(y);}}
for(let x=0;x<N;x++)if(ok[x]){total++;out(x,y=>{deg[y]++;edges++})}
let first=0,last=0,best=0;for(let x=0;x<N;x++)if(ok[x]&&!deg[x]){queue[last++]=x;dp[x]=1}
while(first<last){const x=queue[first++];best=Math.max(best,dp[x]);out(x,y=>{dp[y]=Math.max(dp[y],dp[x]+1);if(!--deg[y])queue[last++]=y})}
return {H,W,total,edges,remaining:total-last,best}
}

function hot(H,W,L){
 const N=H*W,gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a};
 const good=Uint8Array.from({length:W},(_,a)=>+(gcd(a,W)===1)), e=new Int32Array(2*N).fill(-1), st=[], G=new Int16Array(N);
 const id=(g,a)=>(g-1)*W+a;
 for(let g=1;g<=H;g++)for(let a=0;a<W;a++)if(good[a]&&good[(a+g)%W]){const x=id(g,a);st.push(x);G[x]=g;}
 for(const x of st){const g=G[x],a=(x%W+g)%W;for(let j=0;j<2;j++){const h=j?(g<H?g+1:1):(g>1?g-1:H);if(good[(a+h)%W])e[2*x+j]=id(h,a);}}
 const prime=(p)=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true};
 function admiss(gaps){for(let q=3;q<=gaps.length+1;q+=2)if(W%q&&prime(q)){let y=0,S=new Set([0]);for(let a of gaps){y=(y+a)%q;S.add(y);if(S.size===q)return false;}}return true;}
 const probes=[];
 for(let k=L-1;k>=1;k--){
   const dp=[new Uint8Array(N)];
   for(const x of st)dp[0][x]=1;
   for(let j=0;j<k;j++){let a=dp.at(-1),b=new Uint8Array(N),flip=(j&~(k-1))===0;
     for(const x of st){
      for(let t=0;t<2;t++){const y=e[2*x+t];if(y<0)continue;
       const s=a[y];b[x]|=flip&&Math.abs(G[x]-G[y])===H-1?((s&1)<<1)|((s&2)>>1):s;
      }
     }dp.push(b);
   }
   const start=st.filter(x=>dp[k][x]&2);
   if(!start.length)continue;
   let ct=0,pass=0, max=-1,example=[],first=[],a=[];
   function walk(x,r,bit){
     a.push(G[x]);
     if(!r){ct++;if(admiss(a)){pass++;let s=Math.min(a[0],H-a[0],a.at(-1),H-a.at(-1));if(s>max){max=s;example=a.slice();}if(!first.length)first=a.slice();} }
     else for(let t=0;t<2;t++){
       const y=e[2*x+t];if(y<0)continue;
       const flip=((r-1)&~(k-1))===0&&Math.abs(G[x]-G[y])===H-1;
       const b=bit^+flip;if(dp[r-1][y]&(1<<b))walk(y,r-1,b);
     }
     a.pop();
   }
   for(let x of start)walk(x,k,1);
   probes.push({k,starts:start.length,ct,pass,max,example});
   if(pass)break;
 }
 return {H,W,L,probes};
}

function scan(X,caps){
 const a=new Uint8Array((X>>1)+1);
 for(let p=3;p*p<=X;p+=2)if(!a[p>>1])for(let j=p*p;j<=X;j+=2*p)a[j>>1]=1;
 let p=[];for(let j=3;j<=X;j+=2)if(!a[j>>1])p.push(j);
 const out=[];
 for(const H of caps){
 let best=0,when=0,count=0,record=[],hist=[];
 for(let i=1;i+2<p.length;i++){
   let g=(p[i+1]-p[i])/2;if(g>H)continue;
   let seam=[];
   for(let j=i+1;j+1<p.length;j++){
     const h=(p[j+1]-p[j])/2,d=Math.abs(h-g);
     if(h>H||(d!==1&&d!==H-1))break;
     seam.push(+(d===H-1));g=h;
     let k=j-i, parity=0;
     if(k>=2){
       let B=k-1;for(let b=B;;b=(b-1)&B){parity^=seam[b];if(!b)break}
       if(parity){hist[k]=(hist[k]??0)+1;if(k>best){best=k;when=p[i];record=p.slice(i,j+2);count=0;}if(k===best)count++;}
     }
   }
 }
 let r=record.slice(1).map((x,i)=>(x-record[i])/2);while(r.length>1)r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));
 if(r.length&&r[0]!==H-2)throw Error("Forward replay failed");
 out.push({X,H,best,when,count,record,hist})
 }
 return out;
}

const rows=[[5,1155,855,41,40,30,2,2],[8,1155,1422,59,56,33,0,2],[11,15015,22242,162,156,64,5,36]];
for (const [H,W,N,L,f,a,score,count] of rows) {
 const w=dig(H,W),r=hot(H,W,L),p=r.probes.at(-1);
 if(w.remaining||w.total!==N||w.best!==L||r.probes[0].k!==f||p.k!==a||p.max!==score||p.pass!==count)throw Error(JSON.stringify({w,r}));
 let b=p.example;
 while(b.length>1)b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 if(b[0]!==H-2)throw Error("independent triangular witness check");
}
console.log(scan(200000000,[5,8,11,14,17,20,23]));
```
