# Simultaneous contrast translates leave three five-prime Schur supports

Extend the [87-support frontier](gauss_schur_five_prime_residue_hulls_20261211.md). Requiring a mixed chart to satisfy several translated tensor contrasts at once strips **84** of those remaining supports. Only radicals **2310, 2730, 4290** remain unclassified by this certificate. The 8,565 small successful supports, and every support covered by the existing large-prime theorem, inherit the four-prime classification after stripping; no new primary alias shape is asserted on the last three.

## A nonzero contrast has a partner on each coordinate axis

Let B be the retained squarefree core and R the largest prime being tested. For a fixed nonzero tensor step in every retained direction, regard the contrast read of a common value A as a function of its translate x∈Z/B, in CRT coordinates. If A≠0 some translate reads nonzero, since these contrasts span the dual. Along any CRT axis the sum of all translates is zero: the directional difference telescopes over that prime cycle, while the other axis contrasts are held fixed. Therefore each line through this nonzero translate has at least one more nonzero translate. For a given direction p, its offset is jB/p with 1≤j<p; it is one common offset for the entire R-chart, not a different choice in different rows. No need to use the binary direction since its partner has the same corner set.

Now require every residue row to meet *all* the indicated corner sets: the original and one partner for each selected axis. A nonzero contrast requires a nonzero input coefficient somewhere in its corner support. Thus this requirement is necessary without requiring the contrast magnitudes, phases, or signs to agree. Exhaust all possible partner offsets so the certificate holds for whichever actual readings are nonzero.

## The row cost is a small covering problem

For a proposed Fermi mesh point, a single charged site can serve all contrast sets containing it. For any nonempty set J of obligations let d_J be the circular distance to the intersection of the corresponding corner lists, or infinity if empty. The exact relaxed row charge is the minimum, over set partitions of the obligations, of the sum of d_J over blocks. Every actual choice of charged sites covers such a partition. Conversely independent minimizers for the blocks give a cover of no greater cost (if they coincide, count the site only once). The integer replay uses the explicit partitions for two or three obligations and a bitmask recurrence for the remaining cases.

For fixed corner lists the relaxed row charge is a minimum of sums of distances to finitely many sites. Between consecutive sites, each such distance is concave as a function of the center (only the antipode can lie inside, and its slope jump is downward). The pointwise minimum and then the sum across R mesh positions are still concave between all corresponding projected sites. Thus a minimum occurs at a phase where some grid point meets one of those sites. The calculation enumerates only those phases, with all distances in units 1/(BR). If every possible partner choice has charge >1, a mixed chart is impossible at all power scales.

## Exact replay

Input is the 87-support residual list of the cited one-contrast calculation. A single partner removes 67; two partners remove 12 more; allowing one partner on every odd axis removes 5 more. The only survivors are (retained primes; R) = (2,3,5,7;11), (2,3,5,7;13), (2,3,5,11;13). All tests use integer distances and keep the same mesh rotation in every row. This does not assert that the surviving choices come from true common field values.

```js
const input=[[[2,3,5,7],11],[[2,3,5,7],13],[[2,3,5,7],17],[[2,3,5,7],19],[[2,3,5,7],23],[[2,3,5,7],29],[[2,3,5,7],31],[[2,3,5,7],37],[[2,3,5,11],13],[[2,3,5,11],17],[[2,3,5,11],19],[[2,3,5,11],23],[[2,3,5,11],29],[[2,3,5,11],31],[[2,3,5,11],37],[[2,3,5,13],17],[[2,3,5,13],19],[[2,3,5,13],23],[[2,3,5,13],29],[[2,3,5,13],31],[[2,3,5,13],37],[[2,3,5,17],19],[[2,3,5,17],23],[[2,3,5,17],29],[[2,3,5,17],31],[[2,3,5,19],23],[[2,3,5,19],29],[[2,3,5,19],31],[[2,3,5,23],29],[[2,3,5,23],31],[[2,3,5,29],31],[[2,3,7,11],13],[[2,3,7,11],17],[[2,3,7,11],19],[[2,3,7,11],23],[[2,3,7,11],29],[[2,3,7,11],31],[[2,3,7,13],17],[[2,3,7,13],19],[[2,3,7,13],23],[[2,3,7,13],29],[[2,3,7,13],31],[[2,3,7,17],19],[[2,3,7,17],23],[[2,3,7,17],29],[[2,3,7,19],23],[[2,3,7,19],29],[[2,3,11,13],17],[[2,3,11,13],19],[[2,3,11,13],23],[[2,3,11,17],19],[[2,3,11,17],23],[[2,3,11,19],23],[[2,3,13,17],19],[[2,3,13,17],23],[[2,3,13,19],23],[[2,5,7,11],13],[[2,5,7,11],17],[[2,5,7,11],19],[[2,5,7,13],17],[[2,5,7,13],19],[[2,5,7,17],19],[[2,5,11,13],17],[[2,5,11,13],19],[[3,5,7,11],13],[[3,5,7,11],17],[[3,5,7,11],19],[[3,5,7,11],23],[[3,5,7,13],17],[[3,5,7,13],19],[[3,5,7,13],23],[[3,5,7,17],19],[[3,5,7,17],23],[[3,5,7,19],23],[[3,5,11,13],17],[[3,5,11,13],19],[[3,5,11,13],23],[[3,5,11,17],19],[[3,5,11,17],23],[[3,5,11,19],23],[[3,5,13,17],19],[[3,5,13,17],23],[[3,5,13,19],23],[[3,7,11,13],17],[[3,7,11,13],19],[[3,7,11,17],19],[[3,7,13,17],19]];
const test0=function(P,R){
 const B=P.reduce((x,y)=>x*y,1),N=B*R;
 let result=null;
 function inspect(C,steps){
  const C0=new Set(C);
  for(const p of P)if(p>2){
   let okay=true;
   const u=B/p;
   for(let j=1;j<p&&okay;j++){
    const C1=new Set(C.map(x=>(x+j*u)%B));
    const I=C.filter(x=>C1.has(x)).map(x=>x*R);
    const X=C.filter(x=>!C1.has(x)).map(x=>x*R);
    const Y=[...C1].filter(x=>!C0.has(x)).map(x=>x*R);
    const phases=new Set([...C,...C1].map(x=>x*R%B));
    const d=(x,V)=>{
     let m=Infinity;for(const y of V){const a=Math.abs(x-y);m=Math.min(m,a,N-a);}return m;
    };
    for(const h of phases){
      let s=0;
      for(let k=0;k<R&&s<=N;k++){
        const x=h+k*B;s+=Math.min(d(x,I),d(x,X)+d(x,Y));
      }
      if(s<=N){okay=false;break;}
    }
   }
   if(okay){result=[steps.slice(),p];return;}
  }
 }
 function search(i,C,S){
  if(i===P.length){inspect(C,S);return;}
  const p=P[i];for(let k=1;k<=Math.floor(p/2)&&!result;k++){
   const s=k*B/p;search(i+1,[...C,...C.map(x=>(x+s)%B)],[...S,k]);
  }
 }
 search(0,[0],[]);
 return result;
};
const test1=function(P,R){
 const B=P.reduce((x,y)=>x*y,1),N=B*R;let result=null;
 function inspect(C,steps){
  const U=P.filter(p=>p>2);
  for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++){
   const p=U[a],q=U[b];let okay=true;
   for(let j=1;j<p&&okay;j++)for(let k=1;k<q&&okay;k++){
    const C1=new Set(C.map(x=>(x+j*B/p)%B)),C2=new Set(C.map(x=>(x+k*B/q)%B));
    const S=new Set([...C,...C1,...C2]);
    const C0=new Set(C), V=Array.from({length:8},()=>[]);
    for(const x of S){const m=+C0.has(x)+2*C1.has(x)+4*C2.has(x);V[m].push(x*R);}
    const phases=new Set([...S].map(x=>x*R%B));
    for(const h of phases){
     let s=0;
     for(let l=0;l<R&&s<=N;l++){
      const x=h+l*B,I=Array(8).fill(Infinity);
      for(let m=1;m<=7;m++)for(const y of V[m]){const e=Math.abs(x-y);I[m]=Math.min(I[m],e,N-e);}
      for(let m=7;m>=1;m--)for(let k=0;k<3;k++)I[m]=Math.min(I[m],I[m|1<<k]);
      s+=Math.min(I[7],I[3]+I[4],I[5]+I[2],I[6]+I[1],I[1]+I[2]+I[4]);
     }
     if(s<=N){okay=false;break;}
    }
   }
   if(okay){result=[steps.slice(),p,q];return;}
  }
 }
 function search(i,C,S){
  if(i===P.length){inspect(C,S);return;}
  const p=P[i];for(let k=1;k<=Math.floor(p/2)&&!result;k++){
   const s=k*B/p;search(i+1,[...C,...C.map(x=>(x+s)%B)],[...S,k]);
  }
 }
 search(0,[0],[]);return result;
};
const test2=function(P,R){
 const B=P.reduce((x,y)=>x*y,1),N=B*R,A=P.filter(p=>p>2);
 let result=null;
 function inspect(C,steps){
  const lists=A.map(p=>Array.from({length:p-1},(_,j)=>C.map(x=>(x+(j+1)*B/p)%B)));
  const all= (1<<(A.length+1))-1;
  let latest=null;
  function scenario(v,J){
   if(v<A.length){for(let j=0;j<lists[v].length;j++)if(!scenario(v+1,[...J,lists[v][j]]))return false;return true}
   const S=new Map();for(let i=0;i<J.length;i++)for(const x of J[i])S.set(x,(S.get(x)??0)|(1<<i));
   const phases=new Set([...S.keys()].map(x=>x*R%B));
   const L=[...S].map(([x,d])=>[x*R,d]);
   for(const h of phases){
    let z=0;
    for(let j=0;j<R&&z<=N;j++){
     const x=h+j*B,I=Array(all+1).fill(Infinity),dp=Array(all+1).fill(Infinity);dp[0]=0;
     for(const [y,m] of L){const d=Math.abs(x-y);I[m]=Math.min(I[m],d,N-d);}
     for(let m=all;m>=1;m--)for(let i=0;i<J.length;i++)I[m]=Math.min(I[m],I[m|1<<i]);
     for(let m=1;m<=all;m++){
      dp[m]=I[m];for(let a=m;a;a=(a-1)&m){const b=m^a;if(a>b)dp[m]=Math.min(dp[m],I[a]+dp[b]);}
     }
     z+=dp[all];
    }
    if(z<=N)return false;
   }
   return true;
  }
  if(scenario(0,[C]))result=steps.slice();
 }
 function gen(i,C,S){
  if(i===P.length){inspect(C,S);return;}
  const p=P[i];for(let k=1;k<=Math.floor(p/2)&&!result;k++){
   const s=k*B/p;gen(i+1,[...C,...C.map(x=>(x+s)%B)],[...S,k]);
  }
 }
 gen(0,[0],[]);return result;
};
let rest=input;
for(const f of [test0,test1,test2]){rest=rest.filter(([P,R])=>!f(P,R));console.log(rest.length);}
if(JSON.stringify(rest)!=="[[[2,3,5,7],11],[[2,3,5,7],13],[[2,3,5,11],13]]")throw Error("frontier");
console.log(rest);
```
