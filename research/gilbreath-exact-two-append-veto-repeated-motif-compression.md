# Exact Gilbreath veto on edges compressed into periodic motifs

The [constant-run compression](https://github.com/eliottcassidy2000/math/blob/2e0d4093a004d0e1fcffd737d3fb1bd585d5de86/research/gilbreath-two-append-exact-run-compressed-veto.md) extends from a run of a single driver to **arbitrary repeated driver words**. If the edge is stored as B_1 repeated r_1 times, then B_2 repeated r_2 times, and so on, the exact height-H two-append veto costs O((H+1) Σ|B_i|) arithmetic operations. There is no scan or logarithmic powering loop in any r_i. Large repetition counts still enter integer arithmetic.

## Weighted transfer

A driver a sends x to |x−a| and charges x before counting the exit state. For a whole motif B, compute its exit map f on {0,…,H} and the mass w of the positions before the exit, clipped to H. Use one absorbing overflow state for x>H, of charge H. If overflow occurs at the last position before a suffix transfer, the suffix value itself is H; if it occurs earlier, H has already been charged. With any clipped suffix vector V, the exact update across r copies is

```
V_new(x) = min(H, sum_(j=0..r-1) w(f^j(x)) + V(f^r(x))).
```

The finite functional graph of f consists of cycles and in-trees. Peel non-cycle nodes by their incoming-degree count. On each cycle use one doubled prefix-sum array to jump any number of complete laps and then the residual arc. For each cycle vertex traverse its incoming tree, carrying the root-to-current path and its prefix costs. At depth d, if r≤d, jump to the path entry d−r; otherwise pay the tree path and use the cycle formula for r−d remaining steps. This yields all powered exits and charges in O(H+1) arithmetic operations after O((H+1)|B|) preprocessing. In fact non-overflow cycles in this setting have length at most two: a composition of absolute folds is nonexpansive, so its restriction to a finite cycle must be an isometry of a subset of the real line, either identity or reflection. The algorithm does not need that bound.

## Where to read the gates

As in the constant-run note, only strict right-to-left record heights among the tested drivers require a suffix check, since the suffix minima are nonincreasing towards the right. No gate in a nonfinal copy of a motif is such a record: it has an equal later copy. Process each final copy explicitly; needed suffix starts i+2 can also fall just inside the next compressed block. At most its first driver needs separate treatment for these boundary queries. If the physical-positive convention uses a separate first-gate check, split off the initial bounded fragment for that as well. The rest of each repetition is transferred as a whole. Record detection and these splits require work only linear in the total motif description length; the height-state sweep gives the advertised bound. Prefix sums for translating a minimizing state into a first-gap witness can likewise be computed from the motif sums and multiplicities.

A length-two block can be repeated 10^30 times without constructing a longer edge. This does not assert such an edge is a genuine right edge at consecutive primes; the gain applies whenever an edge has a certified compressed description.

## Exact replay

The block routine below checks 307,692 combinations of motif, cap, count and entry state against expansion. The routine returns the powered exit and charge, so it can be applied to any suffix vector.
```js
function motif(B,r,H){
 r=BigInt(r);
 const N=H+2, dead=H+1, f=new Int32Array(N), w=new Float64Array(N);
 for(let x=0;x<N;x++){
  let y=x,c=0;
  for(const a of B){
   if(y>H){c=H;y=dead;break;}
   c=Math.min(H,c+y); y=Math.abs(y-a);
  }
  f[x]=Math.min(y,dead); w[x]=c;
 }
 const indeg=new Int32Array(N), rev=Array.from({length:N},()=>[]);
 for(let x=0;x<N;x++){indeg[f[x]]++;rev[f[x]].push(x);}
 const Q=[];for(let x=0;x<N;x++)if(!indeg[x])Q.push(x);
 for(let p=0;p<Q.length;p++)if(--indeg[f[Q[p]]]===0)Q.push(f[Q[p]]);
 const done=new Uint8Array(N), outF=new Int32Array(N),outC=new Float64Array(N);
 for(let root=0;root<N;root++)if(indeg[root]&&!done[root]){
  const C=[];for(let u=root;!done[u];u=f[u]){C.push(u);done[u]=1;}
  const s=C.length, P=[0];for(let i=0;i<2*s;i++)P.push(P.at(-1)+w[C[i%s]]);
  const cycle=(i,k)=>{
   const a=k/BigInt(s), b=Number(k%BigInt(s)), sum=BigInt(P[s])*a+BigInt(P[i+b]-P[i]);
   return [C[(i+b)%s],sum>=BigInt(H)?H:Number(sum)];
  };
  for(let i=0;i<s;i++){
   const top=C[i], A=[top], S=[0], J=[0];
   [outF[top],outC[top]]=cycle(i,r);
   while(A.length){
    const d=A.length-1,x=A[d];
    if(J[d]>=rev[x].length){A.pop();S.pop();J.pop();continue;}
    const y=rev[x][J[d]++];
    if(indeg[y])continue;
    A.push(y);S.push(S[d]+w[y]);J.push(0);
    const t=d+1;
    if(r<=BigInt(t)){
     const h=t-Number(r);outF[y]=A[h];outC[y]=Math.min(H,S[t]-S[h]);
    }else{
     const [z,c]=cycle(i,r-BigInt(t));outF[y]=z;outC[y]=Math.min(H,S[t]+c);
    }
   }
  }
 }
 return [outF,outC];
}
function brute(B,r,H,x){
 let C=0;for(let j=0;j<r;j++)for(let a of B){
 if(x>H)return [H+1,H];
 C=Math.min(H,C+x);x=Math.abs(x-a);
 }
 return [Math.min(x,H+1),C];
}
let scans=0;for(let n=1;n<=4;n++)for(let z=0;z<6**n;z++){
 const A=Array.from({length:n},(_,i)=>Math.floor(z/6**i)%6);
 for(let H=1;H<=6;H++)for(let r of [0,1,2,3,7,11]){
   const [F,C]=motif(A,r,H);
   for(let x=0;x<=H+1;x++){
      const [f,c]=brute(A,r,H,x);
      if(F[x]!==f||C[x]!==c)throw Error(A+":"+H+":"+r+":"+x);scans++;
   }
 }
}
if(scans!==307692)throw Error("census");

```
This extends the exact finite renewal test to a larger compressed class. It does not establish uniform two-append renewal or bound the true next prime gap.
